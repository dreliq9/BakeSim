"""Retrospective fresh-cultivar and pea substitution holdouts (protocol v0.4)."""

import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from .benchmark_v3 import SHAPE, TEXTURE
from .fit import ridge
from .formulations import Case
from .materials_v4 import CATALOG_V4, FLOUR_ASSAYS, rows
from .mechanics import FULL, Process, simulate
from .thermal_v4 import Boundary

MEASURED = replace(FULL, measured=True)
ARMS = (
    "mean",
    "recipe_ridge",
    "v3_physics",
    "assay_ridge",
    "v4_measured",
    "v4_thermal",
)
GEOMETRY = ("diameter_mm", "stack_height_mm", "specific_volume_ml_g", "stack_mass_g")
FEATURES = {
    "diameter_mm": SHAPE,
    "stack_height_mm": SHAPE,
    "specific_volume_ml_g": SHAPE,
    "stack_mass_g": ("moisture", "loss", "density", "pore", "bound"),
    "hardness_N": TEXTURE,
    "hardness_gf": TEXTURE,
    "springiness": TEXTURE,
    "cohesiveness": TEXTURE,
}


def load_inputs():
    cases, outcomes = {}, {}
    # Cho recipe: 210g premix portion, 242g water. Premix includes oil.
    dry = {"sugar": 22.5, "baking_powder": 7.46, "salt": 2.6, "oil": 11}
    total = 175 + sum(dry.values())
    # Stoichiometric full neutralization from reported bicarbonate content;
    # timing and escape remain model priors, not measured CO2 generation.
    co2_yield = 3.16 / 7.46 * 44.01 / 84.0066
    for name, r in FLOUR_ASSAYS.items():
        g = {**dry, "cho_" + name: 175, "water": total * 242 / 210}
        p = Process(
            duration_s=180,
            mixing_s=20,
            pour_ml=44,
            heating_tau_s=45,
            co2_yield_g_per_g=co2_yield,
        )
        key = "cho:" + name
        cases[key] = Case("cho", name, r["origin"], 0, g, p)
    for r in rows("cho_endpoints_v4.csv"):
        outcomes["cho:" + r["cultivar"]] = {k: float(r[k]) for k in FEATURES if k in r}
    for r in rows("pea_endpoints_v4.csv"):
        level = float(r["replacement_pct"])
        key = "pea:" + str(int(level))
        g = {
            "pea_study_wheat": 200 * (1 - level / 100),
            "pea_study_yellow": 200 * level / 100,
            "sugar": 21.32 + 6.64,
            "baking_powder": 10,
            "oil": 6.64,
            "salt": 1.32,
            "water": float(r["water_g"]),
        }
        p = Process(duration_s=150, mixing_s=120, pour_ml=60, heating_tau_s=45)
        cases[key] = Case("pea", str(int(level)), "level", level, g, p)
        outcomes[key] = {k: float(r[k]) for k in FEATURES if k in r}
    if cases.keys() != outcomes.keys():
        raise ValueError("Inputs and outcomes do not match")
    return cases, outcomes


def physical_features(s):
    p, f = s["profile"], s["final"]

    def lg(x):
        return float(np.log(max(x, 1e-10)))

    return {
        "log_K": lg(s["cold_K_proxy"]),
        "cold_n": s["cold_n_proxy"],
        "log_cold_eta": lg(s["cold_eta_proxy"]),
        "bound": s["cold_bound_fraction"],
        "gluten": s["gluten_network"],
        "particle": p["particle_um"],
        "foam": p["foam"],
        "log_volume": lg(f["volume_ml"]),
        "log_height": lg(f["height_mm"]),
        "log_diameter": lg(f["diameter_cm"]),
        "pore": s["pore_fraction"],
        "gel_peak": p["gel_peak"],
        "density": s["initial_density_g_ml"],
        "log_hardness": lg(s["hardness_proxy"]),
        "log_hot_eta": lg(s["hot_eta_proxy"]),
        "moisture": s["final_moisture_pct"],
        "heat_strength": p["heat_strength"],
        "absorption": s["absorption_proxy"],
        "loss": s["loss_pct"],
    }


def describe(case):
    """Only recipe and independent assays enter the descriptors."""
    sim = {
        "v3_physics": simulate(case.grams, case.process, FULL, catalog=CATALOG_V4),
        "v4_measured": simulate(case.grams, case.process, MEASURED, catalog=CATALOG_V4),
        "v4_thermal": simulate(
            case.grams, case.process, MEASURED, catalog=CATALOG_V4, thermal=Boundary()
        ),
    }
    p = sim["v3_physics"]["profile"]
    comp = [p[k] for k in ("water", "protein", "fat", "fiber", "starch")] + [
        case.percent / 100
    ]
    # Give direct ridge all measured ingredient fields (including ones not
    # consumed by physics), mass weighted; no IDs/families as predictors.
    if case.study == "cho":
        a = FLOUR_ASSAYS[case.name]
        assay = [float(v) for k, v in a.items() if k not in {"origin", "cultivar"}]
    else:
        m = CATALOG_V4["pea_study_yellow"]
        x = case.percent / 100
        assay = [x * m.flour_wac, x * m.flour_foam, x * m.flour_mgc]
    return {
        "recipe_ridge": np.array(comp),
        "assay_ridge": np.array(comp + assay),
        **{k: physical_features(s) for k, s in sim.items()},
    }, sim


def splits(cases):
    kr = [k for k, c in cases.items() if c.study == "cho" and c.family == "KR"]
    us = [k for k, c in cases.items() if c.study == "cho" and c.family == "US"]
    for k in kr:
        yield "cho", "cultivar", [x for x in kr if x != k], [k]
    yield "cho", "origin_transfer", kr, us
    pea = [k for k, c in cases.items() if c.study == "pea"]
    for k in pea:
        if cases[k].percent:
            yield "pea", "level", [x for x in pea if x != k], [k]


def fit_predict(arm, target, train, y, query):
    if arm == "mean":
        pred = float(np.mean(y))
    else:

        def feat(d):
            x = d[arm]
            return (
                [x[k] for k in FEATURES[target]]
                if arm.endswith("physics") or arm.startswith("v4")
                else x
            )

        pred = float(ridge([feat(x) for x in train], y, feat(query)))
    return float(
        np.clip(pred, 0, 1 if target in {"springiness", "cohesiveness"} else np.inf)
    )


def raw(s, target):
    f = s["final"]
    return {
        "diameter_mm": 10 * f["diameter_cm"],
        "stack_height_mm": 4 * f["height_mm"],
        "stack_mass_g": 4 * (s["mass_g"] - f["total_loss_g"]),
        "specific_volume_ml_g": s["specific_volume_ml_g"],
    }[target]


def benchmark(out="results/v04"):
    path = Path(out)
    path.mkdir(parents=True, exist_ok=True)
    cases, outcomes = load_inputs()
    descriptors = {k: describe(c) for k, c in cases.items()}
    predictions, manifest, errors = [], [], {}
    for study, split, train, queries in splits(cases):
        manifest.append([study, split, "|".join(train), "|".join(queries)])
        for q in queries:
            assert q not in train
            for target, actual in outcomes[q].items():
                y = [outcomes[k][target] for k in train]
                for arm in ARMS:
                    pred = fit_predict(
                        arm,
                        target,
                        [descriptors[k][0] for k in train],
                        y,
                        descriptors[q][0],
                    )
                    predictions.append(
                        [study, split, q, target, arm, actual, round(pred, 8)]
                    )
                    errors.setdefault((study, split, target, arm), []).append(
                        (actual, pred)
                    )
                if target in GEOMETRY:
                    for arm, s in descriptors[q][1].items():
                        pred = raw(s, target)
                        method = "raw_" + arm
                        predictions.append(
                            [study, split, q, target, method, actual, round(pred, 8)]
                        )
                        errors.setdefault((study, split, target, method), []).append(
                            (actual, pred)
                        )

    def dump(name, header, data):
        with (path / name).open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(header)
            w.writerows(data)

    dump(
        "predictions.csv",
        ["study", "split", "case", "target", "method", "actual", "prediction"],
        predictions,
    )
    dump("splits.csv", ["study", "split", "train", "test"], manifest)
    scores, summary = [], {}
    for (study, split, target, arm), error in sorted(errors.items()):
        a, p = np.array(error).T
        rmse = float(np.sqrt(np.mean((p - a) ** 2)))
        denom = (
            float(
                np.std(
                    [
                        outcomes[k][target]
                        for k, c in cases.items()
                        if c.study == "cho" and c.family == "KR"
                    ]
                )
            )
            if split == "origin_transfer"
            else float(np.std(a))
        )
        score = rmse / max(denom, 1e-12)
        scores.append(
            {
                "study": study,
                "split": split,
                "target": target,
                "method": arm,
                "n": len(a),
                "rmse": round(rmse, 8),
                "mae": round(float(np.mean(abs(p - a))), 8),
                "bias": round(float(np.mean(p - a)), 8),
                "normalized_rmse": round(score, 8),
            }
        )
        summary.setdefault((study, split, arm), []).append(score)
    report = {
        "scores": scores,
        "summary": [
            {
                "study": s,
                "split": sp,
                "method": m,
                "mean_normalized_rmse": round(float(np.mean(v)), 8),
                "targets": len(v),
            }
            for (s, sp, m), v in sorted(summary.items())
        ],
        "thermal_checks": {
            k: {
                **{t: round(v, 8) for t, v in sims["v4_thermal"]["thermal"].items()},
                "final_C": round(sims["v4_thermal"]["final"]["temp_C"], 8),
            }
            for k, (_, sims) in descriptors.items()
        },
    }
    (path / "metrics.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    return report
