import unittest

import numpy as np

from bakesim import physics_v2 as v2
from bakesim import starch
from bakesim.benchmark import data
from bakesim.development import new_fold
from bakesim.materials import HEATS, mix, study_mix
from bakesim.model import LATENT, START, TIMES
from bakesim.viscosity import estimate


class ModelTests(unittest.TestCase):
    def test_energy_and_bounds(self):
        recipe = v2.study_recipe("wheat")
        times = np.linspace(0, 240, 2401)
        s = v2.solve(recipe, START, times)
        self.assertTrue((np.diff(s[:, 2:5], axis=0) >= -1e-10).all())
        self.assertLess(s[-1, 2], 0.11 * mix(recipe)[0])
        self.assertTrue(((s[:, 3:5] >= 0) & (s[:, 3:5] <= 1)).all())
        capacity = 0.11 * (mix(recipe) @ HEATS) - HEATS[0] * s[:, 2]
        sensible = np.sum(
            (capacity[1:] + capacity[:-1]) / 2 * np.diff(s[:, :2].mean(axis=1))
        )
        self.assertAlmostEqual(s[-1, 5], sensible + s[-1, 6] + s[-1, 7], delta=0.1)
        self.assertAlmostEqual(s[-1, 6], LATENT * s[-1, 2], delta=1e-6)
        self.assertAlmostEqual(
            s[-1, 7],
            0.11 * v2.profile(recipe)[1] * v2.STARCH_HEAT * s[-1, 3],
            delta=1e-6,
        )
        np.testing.assert_allclose(s[:, 5], s[:, 6:9].sum(axis=1), atol=1e-6)
        np.testing.assert_allclose(
            v2.solve(recipe, START), v2.solve(recipe, START, rtol=1e-10), rtol=1e-5
        )

    def test_independent_states(self):
        wheat = v2.solve({"wheat": 20, "water": 80}, START)
        whey = v2.solve({"wpi90": 20, "water": 80}, START)
        sugar = v2.solve({"sugar": 20, "water": 80}, START)
        self.assertGreater(wheat[-1, 3], 0)
        self.assertGreater(whey[-1, 4], 0)
        np.testing.assert_array_equal(whey[:, 3], 0)
        np.testing.assert_array_equal(sugar[:, 3:5], 0)
        with self.assertRaises(ValueError):
            v2.solve({"wheat": 20}, START, [5, 1])

    def test_estimator(self):
        _, vis = data()
        train = [k for k in vis if k != "oats"]
        values = [vis[k] for k in train]
        eta = estimate([study_mix(k) for k in train], values, study_mix("oats"))
        self.assertLessEqual(min(values), eta)
        self.assertGreaterEqual(max(values), eta)
        with self.assertRaises(ValueError):
            estimate([study_mix("oats")], [-1], study_mix("wheat"))

    def test_measurement_leakage(self):
        obs, vis = data()
        train = {k: r for k, r in obs.items() if k != "oats"}
        train_vis = {k: vis[k] for k in train}
        a, predictions = new_fold(train, "oats", train_vis, vis["oats"])
        obs["oats"][:] = -9999
        b, changed = new_fold(train, "oats", train_vis, 0.1)
        self.assertEqual(a, b)
        for k in predictions:
            if k != "v2_measured_eta":
                np.testing.assert_array_equal(predictions[k], changed[k])
        self.assertFalse(
            np.allclose(predictions["v2_measured_eta"], changed["v2_measured_eta"])
        )
        with self.assertRaises(ValueError):
            new_fold(train, "oats", vis)

    def test_starch_holdout(self):
        rows = starch.records()
        train = [r for r in rows if r[1] != 20]
        protein, level, _, control = next(r for r in rows if r[:2] == ("whey", 20))
        pred = starch.predict(train, protein, level, control)
        self.assertEqual(pred.shape, (3,))
        self.assertTrue((pred[:2] > 0).all())
        np.testing.assert_array_equal(
            starch.predict(train, protein, level, control, "none"), control
        )
        with self.assertRaises(ValueError):
            starch.predict(train, protein, 40, control)
        with self.assertRaises(ValueError):
            starch.predict(train, "unknown", level, control)

    def test_time_shape(self):
        self.assertEqual(
            v2.solve(v2.study_recipe("wheat"), START).shape, (len(TIMES), 9)
        )
