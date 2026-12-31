import unittest
from dataclasses import replace

import numpy as np

from bakesim.benchmark_v4 import MEASURED, describe, fit_predict, load_inputs, splits
from bakesim.materials_v4 import CATALOG_V4
from bakesim.mechanics import FULL, profile, simulate
from bakesim.thermal_v4 import Boundary, properties


class TestMeasuredPhysics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases, cls.outcomes = load_inputs()

    def test_assays_are_lot_specific_and_opt_in(self):
        m = CATALOG_V4["cho_Baekjoong"]
        self.assertEqual(m.water_src_pct, 62.57)
        self.assertEqual(m.dry_gluten, 0.0776)
        self.assertIsNone(m.whc)
        self.assertAlmostEqual(
            CATALOG_V4["pea_study_yellow"].flour_wac, (2.08 + 2.16 + 1.97) / 3
        )
        case = self.cases["cho:Baekjoong"]
        base = profile(case.grams, FULL, CATALOG_V4)
        new = profile(case.grams, MEASURED, CATALOG_V4)
        self.assertAlmostEqual(new["gluten"], 175 / sum(case.grams.values()) * 0.0776)
        self.assertGreater(new["uptake"], base["uptake"])
        self.assertNotIn("network_tau_s", base)
        self.assertGreater(new["network_tau_s"], 60)

    def test_measurements_change_constitutive_response(self):
        c = self.cases["cho:Baekjoong"]
        c2 = CATALOG_V4.copy()
        c2["cho_Baekjoong"] = replace(
            c2["cho_Baekjoong"], rva_hold_rvu=300, amylose_pct=15, water_src_pct=70
        )
        a = simulate(c.grams, c.process, MEASURED, catalog=CATALOG_V4)
        b = simulate(c.grams, c.process, MEASURED, catalog=c2)
        self.assertGreater(b["cold_bound_fraction"], a["cold_bound_fraction"])
        self.assertGreater(b["hot_eta_proxy"], a["hot_eta_proxy"])
        legacy = simulate(c.grams, c.process, FULL, catalog=CATALOG_V4)
        self.assertEqual(legacy, simulate(c.grams, c.process, FULL, catalog=c2))

    def test_thermal_ledger_and_convergence(self):
        c = self.cases["pea:20"]
        a = simulate(
            c.grams,
            c.process,
            MEASURED,
            catalog=CATALOG_V4,
            thermal=Boundary(),
            step_s=2,
        )
        b = simulate(
            c.grams,
            c.process,
            MEASURED,
            catalog=CATALOG_V4,
            thermal=Boundary(),
            step_s=1,
        )
        for s in (a, b):
            self.assertLess(abs(s["thermal"]["residual_J"]), 1e-4)
            self.assertAlmostEqual(s["initial_ml"], 60)
            self.assertLessEqual(s["final"]["temp_C"], 100.0)
            self.assertAlmostEqual(
                s["final"]["water_loss_g"], s["thermal"]["water_loss_g"]
            )
            losses = np.array([r["water_loss_g"] for r in s["trace"]])
            self.assertTrue((np.diff(losses) >= 0).all())
            self.assertLessEqual(losses[-1], s["mass_g"] * s["profile"]["water"])
        self.assertAlmostEqual(a["final"]["temp_C"], b["final"]["temp_C"], delta=1)
        self.assertAlmostEqual(
            a["final"]["water_loss_g"], b["final"]["water_loss_g"], delta=0.2
        )

    def test_material_thermal_properties(self):
        cp, low, high = properties([1, 0, 0, 0, 0, 0], 25)
        self.assertAlmostEqual(cp, 4177.3481875)
        self.assertAlmostEqual(low, high)
        cp, lo, hi = properties([0.5, 0.1, 0.1, 0.2, 0.08, 0.02], 75)
        self.assertGreater(cp, 2000)
        self.assertTrue(0 < lo <= hi < 1)
        with self.assertRaises(ValueError):
            properties([1, -1, 0, 0, 0, 1], 25)

    def test_split_and_input_leakage(self):
        seen = set()
        for study, split, train, test in splits(self.cases):
            self.assertFalse(set(train) & set(test))
            seen.update(test)
            if split == "origin_transfer":
                self.assertEqual(len(train), 13)
                self.assertEqual(len(test), 2)
            if study == "pea":
                self.assertIn("pea:0", train)
        self.assertEqual(len(seen), 20)
        self.assertNotIn("pea:0", seen)
        c = self.cases["cho:Baekjoong"]
        d1, _ = describe(c)
        y = self.outcomes["cho:Baekjoong"].copy()
        y["diameter_mm"] = 999999  # held-out label not supplied to fit
        d2, _ = describe(c)
        np.testing.assert_array_equal(d1["assay_ridge"], d2["assay_ridge"])
        self.assertEqual(fit_predict("mean", "diameter_mm", [], [1, 3], d1), 2)


if __name__ == "__main__":
    unittest.main()
