"""Post-freeze resolution diagnostic; never replaces primary frozen scoring."""

import argparse
import json
from dataclasses import replace
from pathlib import Path

from bakesim.benchmark_v6 import PRIMARY, load_targets, pred
from bakesim.formulations_v6 import CATALOG_V6, inputs
from bakesim.mechanics import simulate
from bakesim.physics_v5 import ALL, MEASURED, simulate_v5
from bakesim.physics_v6 import simulate_v6


def run(out):
    cases, bounds, extras, _, _ = inputs()
    resolution = {}
    for key in ("chickpea:NP", "egg:WL", "blackrice:Control", "sorghum:normal_spb"):
        c = cases[key]
        resolution[key] = {}
        for dt, cells in ((2, 7), (1, 7), (0.5, 7), (1, 13)):
            s = simulate_v6(
                c.grams,
                c.process,
                boundary=bounds[key],
                catalog=CATALOG_V6,
                step_s=dt,
                cells=cells,
                **extras[key],
            )
            f = s["final"]
            resolution[key][f"{dt}s-{cells}cells"] = {
                "volume_ml": f["volume_ml"],
                "height_mm": f["height_mm"],
                "diameter_cm": f["diameter_cm"],
                "loss_g": f["total_loss_g"],
                "thermal_residual_J": s["thermal"]["residual_J"],
            }
    y = load_targets()
    pancake = {}
    for key, c in cases.items():
        if c.study != "sorghum":
            continue
        # Common half-second step for all models on the subset with sensitivity.
        p = {"catalog": CATALOG_V6, "step_s": 0.5}
        sims = {
            "v4": simulate(c.grams, c.process, MEASURED, thermal=bounds[key], **p),
            "v5": simulate_v5(
                c.grams, c.process, boundary=bounds[key], **extras[key], **p
            ),
            "v5_minus_bubbles": simulate_v5(
                c.grams,
                c.process,
                boundary=bounds[key],
                modules=replace(ALL, bubbles=False),
                **extras[key],
                **p,
            ),
            "v6": simulate_v6(
                c.grams, c.process, boundary=bounds[key], **extras[key], **p
            ),
        }
        pancake[key] = {
            arm: {
                t: {"prediction": pred(s)[t], "observed": y[key][t]}
                for t in PRIMARY["sorghum"]
            }
            for arm, s in sims.items()
        }
    Path(out).write_text(
        json.dumps({"resolution": resolution, "pancake_half_s": pancake}, indent=2)
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="results/v06/resolution.json")
    run(p.parse_args().out)
