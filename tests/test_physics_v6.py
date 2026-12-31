import unittest
from dataclasses import replace

import numpy as np

from bakesim.closures_v6 import BatterAssays, VentedBubbles, measured_hb
from bakesim.formulations_v6 import CATALOG_V6, inputs
from bakesim.mechanics import Process
from bakesim.physics_v6 import ALL_V6, simulate_v6
from bakesim.thermal_v4 import Boundary


class V6Tests(unittest.TestCase):
    def test_curve(self):
        r = {"K": 20.0, "n": 0.5, "G_storage": 30.0}
        a = BatterAssays(
            curve=((25.0, 10.0, 0.5, 1.0, 100.0), (75.0, 40.0, 0.7, 9.0, 900.0))
        )
        k, n, y, g = measured_hb(r, r, 50.0, 0.2, a)
        self.assertAlmostEqual(k, 20.0)
        self.assertAlmostEqual(n, 0.6)
        self.assertAlmostEqual(y, 5.0)
        self.assertAlmostEqual(g, 500.0)
        with self.assertRaises(ValueError):
            BatterAssays(density_g_ml=1.3, degassed_density_g_ml=1.2)

    def test_rupture_conservation(self):
        b = VentedBubbles.seed(0.001, 25.0)
        b.advance(0.0002, 80.0, 10.0, 100.0, 0.02, 1.0, 0.5, 10.0, 10.0, 100.0)
        self.assertGreater(b.open_ml, 0)
        self.assertLessEqual(b.air.sum(), 0.001)
        self.assertLessEqual(b.co2.sum(), 0.0002)
        self.assertGreater(b.ruptured_mol, 0)
        self.assertTrue((b.population.number >= 0).all())

    def test_oven_and_measured_density(self):
        g = {"wheat": 100, "egg": 30, "water": 80, "baking_powder": 4}
        p = Process(duration_s=300, mass_g=50, pour_ml=None, pan_area_cm2=28)
        s = simulate_v6(
            g,
            p,
            boundary=Boundary(oven=True, air_C=180),
            assays=BatterAssays(density_g_ml=1.03, K_Pa_sn=15, n=0.6),
        )
        self.assertEqual(s["initial_density_g_ml"], 1.03)
        self.assertAlmostEqual(s["cold_K_proxy"], 15.0)
        self.assertAlmostEqual(s["cold_n_proxy"], 0.6)
        self.assertGreater(s["thermal"]["radiation_J"], 0.0)
        self.assertGreater(s["thermal"]["side_heat_J"], 0.0)
        self.assertLess(abs(s["thermal"]["residual_J"]), 1e-6)
        self.assertAlmostEqual(
            s["prepour_released_co2_mol"] + s["max_co2_mol"],
            s["total_potential_co2_mol"],
        )
        f = s["final"]
        self.assertAlmostEqual(
            f["co2_generated_mol"], f["co2_escaped_mol"] + f["co2_retained_mol"]
        )
        self.assertAlmostEqual(
            s["seed_air_mol"], f["air_escaped_mol"] + f["air_retained_mol"]
        )
        self.assertTrue(np.isfinite(f["volume_ml"]))

    def test_ablations_and_inputs(self):
        g = {"wheat": 100, "water": 120, "baking_powder": 4}
        p = Process(duration_s=120)
        for flag in ("venting", "thermal"):
            s = simulate_v6(g, p, modules=replace(ALL_V6, **{flag: False}))
            self.assertGreater(s["final"]["height_mm"], 0.0)
        c, _b, _e, a, r = inputs()
        self.assertEqual(len(c), 23)
        self.assertEqual(sum(x is not None for x in a.values()), 19)
        self.assertTrue(all(k in c for k in r.values()))
        self.assertIn("cpi_plasma", CATALOG_V6)
