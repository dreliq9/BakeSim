import unittest
from dataclasses import replace

import numpy as np

from bakesim import mechanics as m
from bakesim.benchmark_v3 import METHODS, describe, fold, splits
from bakesim.formulations import load_cases


class TestMechanics(unittest.TestCase):
    def setUp(self):
        self.recipe = {
            "wheat": 35,
            "water": 50,
            "egg": 10,
            "oil": 4,
            "baking_powder": 1,
        }

    def test_material_assay_and_missing(self):
        self.assertEqual(m.CATALOG["pulse_PI"].whc, 3.45)
        self.assertEqual(m.CATALOG["cake_W"].whc, 0)
        self.assertIsNone(m.CATALOG["cake_R"].whc)
        self.assertAlmostEqual(m.CATALOG["grain_FWF"].protein, 0.129 * (1 - 0.1021))
        for mat in m.CATALOG.values():
            self.assertAlmostEqual(
                sum(
                    [mat.water, mat.protein, mat.fat, mat.starch, mat.fiber, mat.other]
                ),
                1,
            )
        p = m.profile(self.recipe)
        self.assertTrue(p["warnings"])
        self.assertGreater(
            m.profile({"pulse_PI": 20, "water": 80})["uptake"],
            m.profile({"pulse_CC": 20, "water": 80})["uptake"],
        )

    def test_water_conservation(self):
        s = m.simulate(self.recipe)
        w = s["profile"]["water"] * s["mass_g"]
        loss = np.array([x["water_loss_g"] for x in s["trace"]])
        self.assertTrue((np.diff(loss) >= 0).all())
        self.assertTrue((loss <= w + 1e-10).all())
        self.assertAlmostEqual(
            s["final_moisture_pct"] * (s["mass_g"] - s["final"]["total_loss_g"]) / 100,
            w - loss[-1],
        )

    def test_gas_conservation(self):
        s = m.simulate(self.recipe)
        for row in s["trace"]:
            self.assertAlmostEqual(
                row["co2_retained_mol"] + row["co2_escaped_mol"],
                row["co2_generated_mol"],
            )
            self.assertAlmostEqual(
                row["air_retained_mol"] + row["air_escaped_mol"], s["seed_air_mol"]
            )
            self.assertGreaterEqual(row["co2_retained_mol"], -1e-12)
            self.assertLessEqual(row["co2_generated_mol"], s["max_co2_mol"] + 1e-12)
            self.assertAlmostEqual(
                row["total_loss_g"],
                row["water_loss_g"] + 44.01 * row["co2_escaped_mol"],
            )
        no = m.simulate(self.recipe, options=replace(m.FULL, gas=False))
        self.assertEqual(no["max_co2_mol"], 0)
        self.assertEqual(no["pore_fraction"], 0)
        self.assertGreater(s["final"]["volume_ml"], no["final"]["volume_ml"])

    def test_network_and_rheology(self):
        s = m.simulate(self.recipe)
        self.assertGreater(s["gluten_network"], 0)
        no = m.simulate(
            {"rice": 35, "water": 50, "egg": 10, "oil": 4, "baking_powder": 1}
        )
        self.assertEqual(no["gluten_network"], 0)
        short = m.simulate(self.recipe, replace(m.DEFAULT, mixing_s=0))
        self.assertEqual(short["gluten_network"], 0)
        p = s["profile"]
        slow = m.rheology(p, p["water"], 0, 0, s["gluten_network"], 25, shear_s=10)
        fast = m.rheology(p, p["water"], 0, 0, s["gluten_network"], 25, shear_s=200)
        self.assertGreater(slow["eta"], fast["eta"])
        hot = m.rheology(p, p["water"], 0.9, 0.9, s["gluten_network"], 90)
        self.assertGreater(hot["G_storage"], slow["G_storage"])

    def test_resolution_and_bounds(self):
        aa = m.simulate(self.recipe, step_s=2)
        bb = m.simulate(self.recipe, step_s=1)
        for k in ("volume_ml", "water_loss_g", "diameter_cm"):
            self.assertAlmostEqual(aa["final"][k] / bb["final"][k], 1, delta=0.035)
        for row in aa["trace"]:
            self.assertTrue(0 <= row["starch_set"] <= 1)
            self.assertTrue(0 <= row["protein_set"] <= 1)
            self.assertGreater(row["volume_ml"], 0)
        with self.assertRaises(ValueError):
            m.simulate({"sugar": 1})
        with self.assertRaises(ValueError):
            m.Process(mass_g=20)

    def test_rheology_curve(self):
        rows = m.rheology_curve(
            self.recipe, shear_rates=(10.0, 200.0), temperatures=(25.0, 90.0)
        )
        self.assertEqual(len(rows), 4)
        self.assertGreater(rows[0]["eta_proxy_Pa_s"], rows[1]["eta_proxy_Pa_s"])
        with self.assertRaises(ValueError):
            m.rheology_curve(self.recipe, temperatures=(110.0,))

    def test_dataset_families_and_leakage(self):
        cases, y = load_cases()
        self.assertEqual(len(cases), 53)
        self.assertEqual(y["pulse:EP"]["K_Pa_sn"], 14.025)
        self.assertEqual(y["cake:W45"]["specific_volume_ml_g"], 3.45)
        self.assertEqual(y["dough:S30"]["absorption_pct"], 94.4)
        self.assertEqual(y["grain:BKF100"]["hardness_N"], 33.45)
        for _, _, _, train, test in splits(cases):
            self.assertFalse(set(train) & set(test))
        train = ["pulse:EP", "pulse:CC", "pulse:SC"]
        q = "pulse:CI"
        d = {k: describe(cases[k]) for k in train + [q]}
        for method in METHODS:
            a = fold(
                [d[k] for k in train],
                [y[k]["K_Pa_sn"] for k in train],
                d[q],
                "K_Pa_sn",
                method,
            )
            y[q]["K_Pa_sn"] = -9999
            b = fold(
                [d[k] for k in train],
                [y[k]["K_Pa_sn"] for k in train],
                d[q],
                "K_Pa_sn",
                method,
            )
            self.assertEqual(a, b)
