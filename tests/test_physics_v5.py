import unittest
from dataclasses import replace

import numpy as np

from bakesim.formulations_v5 import CATALOG_V5, inputs
from bakesim.mechanics import Process
from bakesim.physics_v5 import (
    ALL,
    Bubbles,
    hb,
    kinetics,
    protein_step,
    simulate_v5,
    spread,
)
from bakesim.spatial_v5 import Slab
from bakesim.thermal_v4 import Boundary


class TestV5(unittest.TestCase):
    def test_hb_and_arrest(self):
        r = {"K": 10.0, "n": 0.5}
        s, k, n, y = hb(r, 10.0)
        self.assertGreater(hb(r, 100.0)[0], s)
        self.assertEqual(spread(0.05, 30, k, n, 1e6, 1.1, 1.0), 0.05)
        self.assertGreater(spread(0.02, 30, k, n, y, 1.1, 1.0), 0.02)

    def test_gas_population(self):
        b = Bubbles.seed(0.001, 25)
        self.assertGreater(b.volume(80), b.volume(25))
        a = b.air.sum()
        b.advance(0.0001, 70, 2.0, 1.0, 0.01, 0.3, 0.5, 2.0)
        self.assertLessEqual(b.air.sum(), a)
        self.assertLessEqual(b.co2.sum(), 0.0001)
        self.assertTrue((b.number >= 0).all())
        self.assertGreater(b.volume(70), 0.0)

    def test_species(self):
        values = []
        for name in ("matos_egg", "matos_casein"):
            pop = kinetics({name: 20, "water": 80}, CATALOG_V5)
            state = np.zeros((len(pop), 1))
            _, strength = protein_step(state, pop, [85.0], [0.8], 60.0)
            values.append(strength)
        self.assertGreater(values[0], 0.0)
        self.assertEqual(values[1], 0.0)

    def test_slab_conservation_gradient(self):
        s = Slab.create({"wheat": 100, "water": 100}, CATALOG_V5, 40, 25.0)
        for _ in range(60):
            s.advance(Boundary(), 50, 10, 0.5, 1.0)
        self.assertGreater(s.temperature[0], s.temperature[-1])
        self.assertGreater(s.lost_kg, 0.0)
        self.assertLess(abs(s.residual_J), 1e-7)
        self.assertTrue((s.masses >= 0).all())

    def test_simulation_closure_and_refinement(self):
        g = {"wheat": 100, "water": 100, "egg": 25, "baking_powder": 3}
        p = Process(duration_s=120)
        s = simulate_v5(g, p)
        fine = simulate_v5(g, p, step_s=0.5, cells=11)
        for res in (s, fine):
            f = res["final"]
            self.assertAlmostEqual(
                f["co2_generated_mol"],
                f["co2_escaped_mol"] + f["co2_retained_mol"],
                places=12,
            )
            self.assertAlmostEqual(
                res["seed_air_mol"],
                f["air_escaped_mol"] + f["air_retained_mol"],
                places=12,
            )
            self.assertLess(abs(res["thermal"]["residual_J"]), 1e-6)
            self.assertTrue(0 <= res["pore_fraction"] < 1)
        self.assertLess(
            abs(s["final"]["height_mm"] / fine["final"]["height_mm"] - 1), 0.15
        )
        for k in ("rheology", "bubbles", "spatial", "proteins"):
            res = simulate_v5(g, p, modules=replace(ALL, **{k: False}))
            self.assertGreater(res["final"]["volume_ml"], 0.0)

    def test_recipe_input_independence(self):
        cases, boundaries, extras = inputs()
        self.assertEqual(len(cases), 16)
        self.assertEqual(cases.keys(), boundaries.keys())
        self.assertEqual(cases.keys(), extras.keys())
