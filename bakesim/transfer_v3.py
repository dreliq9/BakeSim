"""Zero-shot pulse-pancake loss check using unchanged v2 fit and v3 priors."""

import csv
import json
from dataclasses import replace
from math import pi
from pathlib import Path

import numpy as np

from . import mechanics, physics_v2
from .fit import features, transfer
from .formulations import load_cases
from .materials import ROOT, study_mix
from .model import Process


def v2_profile(grams):
    p = mechanics.profile(grams, mechanics.V2)
    # Factual ash unavailable for all lots. Residual assigned to carbohydrate
    # thermal class; no fabricated ash measurements.
    c = np.array(
        [
            p["water"],
            0.0,
            p["fat"],
            p["protein"],
            p["fiber"],
            max(0.0, 1 - sum(p[k] for k in ("water", "fat", "protein", "fiber"))),
        ]
    )
    c /= c.sum()
    thermal = np.zeros(3)
    total = sum(grams.values())
    for name, g in grams.items():
        m = mechanics.CATALOG[name]
        amount = g / total * m.protein
        if m.kind == "egg":
            thermal += amount * np.array([0.5, 0, 0.5])
        elif m.kind == "whey":
            thermal[1] += amount
        elif m.kind == "milk":
            thermal[1] += 0.2 * amount
        else:
            thermal[2] += amount
    return c, min(c[5], p["starch"]), thermal


def benchmark(out):
    dest = Path(out)
    cases, targets = load_cases()
    calibration = json.loads((ROOT / "exploration_v2.json").read_text())
    x = [features(study_mix(k)) for k in calibration]
    logs = list(calibration.values())
    area = pi * 5**2
    p = Process(
        mass_g=44,
        diameter_mm=100,
        thickness_mm=40 / area * 10,
        plate_C=200,
        power_W=947 * (100 / 180) ** 2,
        initial_C=25,
        air_C=25,
    )
    rows = []
    errors = {"v2_zero_shot": [], "v3_zero_shot": []}
    for k, case in cases.items():
        if case.study != "pulse":
            continue
        c, st, pr = v2_profile(case.grams)
        pars = transfer(x, logs, features(c))
        s = physics_v2.solve_profile(c, st, pr, pars, [300], p)
        v2loss = float(s[-1, 2] * 1e5 / p.mass_g)
        p3 = replace(case.process, pour_ml=None, mass_g=44, pan_area_cm2=area)
        v3loss = mechanics.simulate(case.grams, p3)["loss_pct"]
        actual = targets[k]["loss_pct"]
        for name, pred in (("v2_zero_shot", v2loss), ("v3_zero_shot", v3loss)):
            rows.append([k, name, actual, round(float(pred), 8)])
            errors[name].append(pred - actual)
    with (dest / "zero_shot_loss.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case", "method", "measured_loss_pct", "predicted_loss_pct"])
        w.writerows(rows)
    summary = {
        k: {
            "rmse_pp": round(float(np.sqrt(np.mean(np.square(e)))), 8),
            "mae_pp": round(float(np.mean(np.abs(e))), 8),
            "n": len(e),
        }
        for k, e in errors.items()
    }
    (dest / "zero_shot_metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary
