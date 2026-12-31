import unittest
from dataclasses import replace

import numpy as np

from bakesim.formulations_v7 import BLEND_ASSAYS, CATALOG_V7, inputs
from bakesim.gel_v7 import STARCH_ASSAYS, starch_population
from bakesim.mechanics import Process
from bakesim.multiphase_v7 import (
    MultiphaseBubbles,
    henry,
    saturation_pa,
    vapor_transfer,
)
from bakesim.physics_v7 import ALL_V7, simulate_v7
from bakesim.spatial_v6 import OvenSlab
from bakesim.thermal_v4 import Boundary


class V7Tests(unittest.TestCase):
    def test_constants(self):
        self.assertAlmostEqual(henry(25), 0.035)
        self.assertLess(henry(90), henry(25))
        self.assertAlmostEqual(saturation_pa(100), 101325, delta=1000)
        self.assertGreater(saturation_pa(80), saturation_pa(40))

    def test_phase_exchange(self):
        h = OvenSlab.create({"water": 100, "wheat": 100}, CATALOG_V7, 50, 25)
        h.temperature[:] = 80
        h.input_J = h.sensible_J
        initial = h.masses[:, 0].sum()
        evap = vapor_transfer(h, 1e-4)
        self.assertGreater(evap, 0)
        self.assertAlmostEqual(vapor_transfer(h, -evap), -evap)
        self.assertAlmostEqual(h.masses[:, 0].sum(), initial)
        self.assertAlmostEqual(h.residual_J, 0, places=8)
        b = MultiphaseBubbles.seed(1e-4, 25)
        b.advance(0.0001, 80, 20, 5, 0.03, 0.5, 0.8, 1, 30, 100, h, 0.02, 0.9)
        self.assertGreater(b.dissolved, 0)
        self.assertGreater(b.vapor.sum(), 0)
        self.assertAlmostEqual(b.co2.sum() + b.dissolved + b.escaped_co2, 0.0001)
        self.assertAlmostEqual(b.air.sum() + b.escaped_air, 1e-4)

    def test_adaptive_ledgers_and_events(self):
        g = {"wheat": 100, "water": 120, "egg": 25, "baking_powder": 3}
        p = Process(duration_s=180, mass_g=50, pour_ml=None)
        s = simulate_v7(g, p, catalog=CATALOG_V7, flip_s=87.3, step_s=4)
        self.assertTrue(any(abs(x["seconds"] - 87.3) < 1e-8 for x in s["trace"]))
        self.assertEqual(s["final"]["seconds"], 180)
        self.assertGreater(s["numerics"]["rejected"], 0)
        self.assertGreater(s["thermal"]["gel_latent_J"], 0)
        self.assertLess(abs(s["thermal"]["residual_J"]), 1e-6)
        for k in ("co2_residual_mol", "air_residual_mol", "water_residual_g"):
            self.assertLess(abs(s["gas_balance"][k]), 1e-8)
        tighter = simulate_v7(
            g, p, catalog=CATALOG_V7, flip_s=87.3, step_s=2, tolerance=0.0125
        )
        self.assertLess(
            abs(s["final"]["volume_ml"] / tighter["final"]["volume_ml"] - 1), 0.10
        )

    def test_microstructure_and_ablation(self):
        self.assertLess(STARCH_ASSAYS["wheat"].onset_C, STARCH_ASSAYS["rice"].onset_C)
        g = {"corn_starch": 100, "water": 150}
        a = starch_population(g, CATALOG_V7, {}, True, True)
        b = starch_population(g, CATALOG_V7, {}, True, False)
        self.assertNotEqual(a[0, 6], b[0, 6])
        c, _, _, _, _ = inputs()
        self.assertEqual(len(c), 20)
        self.assertEqual(len(BLEND_ASSAYS), 7)
        for mod in ("multiphase", "gelation", "microstructure", "adaptive"):
            result = simulate_v7(
                g,
                Process(duration_s=120),
                catalog=CATALOG_V7,
                modules=replace(ALL_V7, **{mod: False}),
                boundary=Boundary(oven=True, air_C=180),
            )
            self.assertTrue(np.isfinite(result["final"]["volume_ml"]))
            self.assertLess(abs(result["gas_balance"]["water_residual_g"]), 1e-8)


if __name__ == "__main__":
    unittest.main()
