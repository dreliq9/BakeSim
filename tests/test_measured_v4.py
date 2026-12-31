import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import replace
from pathlib import Path
from unittest import mock

import numpy as np

from bakesim import benchmark_v4, cli
from bakesim.benchmark_v4 import MEASURED, describe, load_inputs, splits
from bakesim.materials_v4 import CATALOG_V4
from bakesim.mechanics import FULL, profile, simulate
from bakesim.thermal_v4 import LATENT, Boundary, HeatState, properties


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

    def test_held_out_labels_do_not_reach_predictions(self):
        # One fold per split type on a small subset, so that no perturbed
        # case is ever in a training set.
        kr = ["cho:Baekjoong", "cho:Goso", "cho:Jojoong", "cho:Uri", "cho:Jopoom"]
        us = ["cho:Tv8535", "cho:Usg3612"]
        pea = ["pea:0", "pea:2", "pea:5", "pea:10", "pea:20"]
        folds = [
            ("cho", "cultivar", kr[1:], kr[:1]),
            ("cho", "origin_transfer", kr[1:], us),
            ("pea", "level", pea[:-1], pea[-1:]),
        ]
        cases = {k: self.cases[k] for k in kr + us + pea}
        cached = {id(c): describe(c) for c in cases.values()}

        def run(perturbed):
            outcomes = {
                k: {
                    t: v * 1.5 if k in perturbed else v
                    for t, v in self.outcomes[k].items()
                }
                for k in cases
            }
            with (
                tempfile.TemporaryDirectory() as out,
                mock.patch.object(
                    benchmark_v4, "load_inputs", return_value=(cases, outcomes)
                ),
                mock.patch.object(
                    benchmark_v4, "describe", side_effect=lambda c: cached[id(c)]
                ),
                mock.patch.object(benchmark_v4, "splits", return_value=folds),
            ):
                benchmark_v4.benchmark(out)
                with (Path(out) / "predictions.csv").open() as f:
                    return list(csv.DictReader(f))

        base = run(set())
        self.assertEqual(
            {r["method"] for r in base} & set(benchmark_v4.ARMS),
            set(benchmark_v4.ARMS),
        )
        shifted = run({q for *_, queries in folds for q in queries})
        self.assertEqual(len(base), len(shifted))
        for a, b in zip(base, shifted, strict=True):
            self.assertNotEqual(a["actual"], b["actual"])
            self.assertEqual(a["prediction"], b["prediction"], a)

        # Control: the same perturbation on training labels must show up.
        moved = run({"cho:Goso", "pea:2"})
        changed = {
            (a["split"], a["method"])
            for a, b in zip(base, moved, strict=True)
            if a["prediction"] != b["prediction"]
        }
        for _, split, *_ in folds:
            for arm in benchmark_v4.ARMS:
                self.assertIn((split, arm), changed)

    def test_zero_amylose_is_kept(self):
        c = self.cases["cho:Baekjoong"]
        for value, expected in ((0.0, 0.0), (14.0, 0.5), (None, 1.0)):
            catalog = CATALOG_V4.copy()
            catalog["cho_Baekjoong"] = replace(
                catalog["cho_Baekjoong"], amylose_pct=value
            )
            p = profile(c.grams, MEASURED, catalog)
            self.assertAlmostEqual(p["amylose_ratio"], expected)


class TestThermalBranches(unittest.TestCase):
    def state(self, temp=25.0):
        s = HeatState.from_recipe(
            {"cho_Baekjoong": 100, "water": 120}, CATALOG_V4, 50, 25.0
        )
        s.temperature_C = temp
        s.input_J = s.sensible_J
        return s

    def step(self, s, boundary, free=0.0, dt=1.0):
        s.advance(boundary, area_cm2=100, height_mm=10, free_water_fraction=free, dt=dt)

    def test_boiling_cap_converts_surplus_to_vapor(self):
        s = self.state(100.0)
        before = s.input_J
        self.step(s, Boundary(contact_W_m2K=1000, air_C=100))
        q = s.input_J - before
        self.assertGreater(q, 0)
        self.assertAlmostEqual(s.temperature_C, 100.0, places=6)
        self.assertAlmostEqual(s.lost_kg, q / LATENT, places=12)
        self.assertLess(abs(s.residual_J), 1e-6)

    def test_oven_heats_both_faces_from_air(self):
        oven = Boundary(oven=True, air_C=180, air_W_m2K=20)
        a, b, c = self.state(), self.state(), self.state()
        self.step(a, oven)
        self.step(b, replace(oven, plate_C=50, contact_W_m2K=900))
        # Same as a griddle whose plate matches the air on both counts.
        self.step(c, Boundary(plate_C=180, air_C=180, contact_W_m2K=20, air_W_m2K=20))
        self.assertGreater(a.temperature_C, 25.0)
        self.assertEqual(a.input_J, b.input_J)
        self.assertAlmostEqual(a.input_J, c.input_J)

    def test_oven_humidity_uses_room_temperature_air(self):
        dry, humid = self.state(60.0), self.state(60.0)
        oven = Boundary(oven=True, air_C=180, relative_humidity=0.0)
        self.step(dry, oven, free=1.0)
        self.step(humid, replace(oven, relative_humidity=1.0), free=1.0)
        self.assertGreater(humid.lost_kg, 0)
        self.assertLess(humid.lost_kg, dry.lost_kg)


class TestCliV4(unittest.TestCase):
    def run_cli(self, recipe, *flags):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "recipe.json"
            path.write_text(json.dumps(recipe))
            out = io.StringIO()
            with (
                mock.patch("sys.argv", ["bakesim", "simulate-v4", str(path), *flags]),
                redirect_stdout(out),
                redirect_stderr(io.StringIO()),
            ):
                cli.main()
        return json.loads(out.getvalue())

    def recipe(self, **process):
        return {
            "grams": {"cho_Baekjoong": 100, "water": 120},
            "process": {"duration_s": 20, **process},
        }

    def ignored(self, result):
        return [w for w in result["warnings"] if w.startswith("Ignored in thermal")]

    def test_ignored_heating_inputs_are_reported(self):
        recipe = self.recipe(heating_tau_s=45, wet_peak_C=95)
        (warning,) = self.ignored(self.run_cli(recipe, "--thermal"))
        self.assertIn("heating_tau_s, wet_peak_C", warning)
        self.assertFalse(self.ignored(self.run_cli(recipe)))
        self.assertFalse(self.ignored(self.run_cli(self.recipe(), "--thermal")))

    def test_oven_rejects_conflicting_plate_temperature(self):
        recipe = self.recipe()
        recipe["boundary"] = {"oven": True, "air_C": 180}
        self.assertGreater(self.run_cli(recipe, "--thermal")["final"]["temp_C"], 25)
        recipe["boundary"]["plate_C"] = 220
        with self.assertRaises(SystemExit):
            self.run_cli(recipe, "--thermal")


if __name__ == "__main__":
    unittest.main()
