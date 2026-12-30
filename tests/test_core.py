import json
import unittest
from pathlib import Path

import numpy as np

from bakesim.benchmark import data, fold, score
from bakesim.cli import simulate
from bakesim.fit import ridge
from bakesim.materials import HEATS, LIBRARY, mix, study_mix
from bakesim.model import LATENT, START, TIMES, Process, solve


class PhysicsTests(unittest.TestCase):
    def test_normalized(self):
        self.assertGreaterEqual(len(LIBRARY), 18)
        for row in LIBRARY.values():
            self.assertAlmostEqual(sum(row), 1)
        np.testing.assert_allclose(
            mix({"wheat": 10, "water": 20}), mix({"wheat": 1, "water": 2})
        )

    def test_bad_requests(self):
        for recipe in [
            {},
            {"milk": 0},
            {"egg": -1},
            {"wheat": float("nan")},
            {"unknown": 1},
        ]:
            with self.assertRaises(ValueError):
                mix(recipe)
        with self.assertRaises(ValueError):
            Process(mass_g=0)
        with self.assertRaises(ValueError):
            solve(study_mix("wheat"), START, [40, 10])

    def test_trace(self):
        c = study_mix("oats")
        s = solve(c, START, np.r_[0, TIMES])
        np.testing.assert_allclose(s[0], [20, 20, 0, 0, 0])
        self.assertTrue((np.diff(s[:, 2]) >= 0).all())
        self.assertTrue((s[:, 2] < c[0] * 0.11).all())
        self.assertTrue(((s[:, 3] >= 0) & (s[:, 3] <= 1)).all())
        np.testing.assert_allclose(s[1:], solve(c, START, rtol=1e-10), rtol=1e-5)

    def test_energy(self):
        c = study_mix("rice")
        s = solve(c, START, np.linspace(0, 240, 2401))
        capacity = 0.11 * (c @ HEATS) - HEATS[0] * s[:, 2]
        sensible = np.sum(
            (capacity[1:] + capacity[:-1]) / 2 * np.diff(s[:, :2].mean(axis=1))
        )
        self.assertAlmostEqual(sensible + LATENT * s[-1, 2], s[-1, 4], delta=0.1)

    def test_process_effect(self):
        c = study_mix("lentil")
        self.assertGreater(
            solve(c, START)[0, 1], solve(c, START, process=Process(plate_C=160))[0, 1]
        )

    def test_extrapolation(self):
        sample = json.loads(Path("examples/blend.json").read_text())
        self.assertIn("unvalidated formulation", simulate(sample)[3])


class ValidationTests(unittest.TestCase):
    def test_text_anchors(self):
        y, _ = data()
        self.assertEqual(len(y), 7)
        self.assertEqual(y["rice"][-1, 1], 21.33)
        self.assertEqual(y["oats"][-1, 1], 9.71)
        self.assertEqual(y["chickpea"][-1, 0], 89.6)
        self.assertEqual(y["spelt"][-1, 0], 91.6)

    def test_split_guard(self):
        y, v = data()
        with self.assertRaises(ValueError):
            fold(y, "wheat", v)

    def test_no_leakage(self):
        y, v = data()
        train = {k: r for k, r in y.items() if k != "oats"}
        first = fold(train, "oats", v)
        y["oats"][:] = -9999
        again = fold(train, "oats", v)
        changed = fold(train, "oats", dict(v, oats=0.1))
        for method, pred in first.items():
            np.testing.assert_array_equal(pred, again[method])
            if "viscosity" not in method:
                np.testing.assert_array_equal(pred, changed[method])
        self.assertFalse(
            np.allclose(first["viscosity_physics"], changed["viscosity_physics"])
        )

    def test_score(self):
        self.assertEqual(
            score(np.array([[[3.0, -4.0]]]))["rmse"], {"surface_C": 3.0, "loss_pp": 4.0}
        )
        np.testing.assert_allclose(ridge([[2], [2]], [[3], [5]], [8]), [4])

    def test_replay(self):
        y, v = data()
        errors = []
        for name in y:
            train = {k: r for k, r in y.items() if k != name}
            errors.append(fold(train, name, v)["recipe_physics"] - y[name])
        metrics = score(np.array(errors))["rmse"]
        self.assertAlmostEqual(metrics["surface_C"], 1.920, delta=0.02)
        self.assertAlmostEqual(metrics["loss_pp"], 2.384, delta=0.02)
