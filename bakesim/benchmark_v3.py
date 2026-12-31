"""Grouped formulation holdouts of new endpoint models.

All input descriptors are computed from recipe, independent assays and
assumed process. Fitting sees only the training target rows.
"""

import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from . import transfer_v3
from .fit import ridge
from .formulations import load_cases
from .mechanics import FULL, V2, simulate

OPTIONS = {
    "v2_style": V2,
    "v3_full": FULL,
    "v3_no_assays": replace(FULL, assays=False),
    "v3_no_gluten": replace(FULL, gluten=False),
    "v3_no_rheology": replace(FULL, rheology=False),
    "v3_no_gas": replace(FULL, gas=False),
}
METHODS = ("mean", "recipe_ridge", "assay_ridge", *OPTIONS)
# Physical readouts selected before scoring. Do not select per fold by test error.
FLOW = ("log_K", "cold_n", "bound", "gluten", "particle", "foam", "log_cold_eta")
SHAPE = (
    "log_volume",
    "log_height",
    "log_diameter",
    "log_cold_eta",
    "gluten",
    "pore",
    "gel_peak",
)
TEXTURE = ("log_hardness", "log_hot_eta", "gluten", "pore", "moisture", "heat_strength")
WATER = ("absorption", "bound", "loss", "moisture", "gluten", "heat_strength")
FEATURES = {
    "K_Pa_sn": FLOW,
    "n": FLOW,
    "flow_cm": FLOW,
    "rva_Pa_s": FLOW,
    "height_mm": SHAPE,
    "diameter_cm": SHAPE,
    "volume_ml": SHAPE,
    "specific_volume_ml_g": SHAPE,
    "density_g_ml": ("density", "foam", "bound", "pore", "gluten"),
    "moisture_pct": WATER,
    "loss_pct": WATER,
    "hardness_N": TEXTURE,
    "springiness": TEXTURE,
    "cookie_hardness_gf": TEXTURE,
    "cookie_spread": SHAPE,
    "absorption_pct": ("absorption", "bound", "gluten", "heat_strength"),
    "development_min": ("gluten", "bound", "log_cold_eta", "heat_strength"),
    "stability_min": ("gluten", "bound", "log_hot_eta", "heat_strength"),
    "min_torque_Nm": ("gluten", "bound", "log_hot_eta", "heat_strength"),
}


def _descriptors(case, option):
    s = simulate(case.grams, case.process, option)
    p = s["profile"]
    f = s["final"]

    def lg(x):
        return float(np.log(max(x, 1e-10)))

    raw = {
        "log_K": lg(s["cold_K_proxy"]),
        "cold_n": s["cold_n_proxy"],
        "log_cold_eta": lg(s["cold_eta_proxy"]),
        "bound": s["cold_bound_fraction"],
        "gluten": s["gluten_network"],
        "particle": p["particle_um"],
        "foam": p["foam"] if option.gas else 0.0,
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
    return raw, s


def describe(case):
    by_method = {}
    for name, option in OPTIONS.items():
        raw, s = _descriptors(case, option)
        by_method[name] = raw
        if name == "v3_full":
            p = s["profile"]
            recipe = np.array(
                [p[k] for k in ("water", "protein", "fat", "fiber", "starch")]
                + [case.percent / 100]
            )
            by_method["recipe_ridge"] = recipe
            by_method["assay_ridge"] = np.r_[
                recipe,
                [
                    p[k]
                    for k in (
                        "uptake",
                        "gel_peak",
                        "foam",
                        "foam_stability",
                        "particle_um",
                        "gel_power",
                        "gluten",
                        "heat_strength",
                    )
                ],
            ]
    return by_method


def fold(train_x, train_y, query_x, target, method):
    """query_x contains only independent inputs; test outcomes not accepted."""
    y = np.array(train_y, float)
    if len(y) < 2 or not np.isfinite(y).all():
        raise ValueError("Insufficient finite training outcomes")
    if method == "mean":
        pred = float(y.mean())
    else:

        def feature(row):
            d = row[method]
            return (
                np.array([d[k] for k in FEATURES[target]]) if method in OPTIONS else d
            )

        pred = float(ridge([feature(r) for r in train_x], y, feature(query_x)))
    # Same physically valid range for all arms.
    return float(np.clip(pred, 0, 1 if target in {"n", "springiness"} else np.inf))


def splits(cases):
    """Training controls retained; each primary fold excludes entire group."""
    for study in ("pulse", "grain", "cake", "dough"):
        keys = [k for k, c in cases.items() if c.study == study]
        non = [k for k in keys if cases[k].family != "control"]
        if study == "dough":
            for pct in sorted({cases[k].percent for k in non}):
                group = [k for k in non if cases[k].percent == pct]
                yield (
                    study,
                    "level",
                    str(pct),
                    [k for k in keys if k not in group],
                    group,
                )
        for family in sorted({cases[k].family for k in non}):
            group = [k for k in non if cases[k].family == family]
            yield study, "family", family, [k for k in keys if k not in group], group
        if study == "pulse":
            group = ["pulse:" + k for k in ("CI", "BBI", "PI")]
            yield study, "isolates", "all", [k for k in keys if k not in group], group
        if study == "cake":
            group = [k for k in non if cases[k].percent == 30]
            yield study, "level30", "all", [k for k in keys if k not in group], group


def benchmark(out="results/v03"):
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=True)
    cases, targets = load_cases()
    desc = {k: describe(c) for k, c in cases.items()}
    rows = []
    manifest = []
    errors = {}
    for study, split, group, train, test in splits(cases):
        manifest.append([study, split, group, "|".join(train), "|".join(test)])
        for q in test:
            assert q not in train
            for target, actual in targets[q].items():
                available = [k for k in train if target in targets[k]]
                for method in METHODS:
                    pred = fold(
                        [desc[k] for k in available],
                        [targets[k][target] for k in available],
                        desc[q],
                        target,
                        method,
                    )
                    errors.setdefault((study, split, target, method), []).append(
                        pred - actual
                    )
                    rows.append(
                        [
                            study,
                            split,
                            group,
                            q,
                            target,
                            method,
                            actual,
                            round(pred, 8),
                        ]
                    )
    with (dest / "predictions.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "study",
                "split",
                "group",
                "held_out",
                "target",
                "method",
                "actual",
                "predicted",
            ]
        )
        w.writerows(rows)
    with (dest / "splits.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["study", "split", "group", "training_cases", "held_out_cases"])
        w.writerows(manifest)
    summary = {}
    for (study, split, target, method), ee in errors.items():
        metrics = (
            summary.setdefault(study, {})
            .setdefault(split, {})
            .setdefault("targets", {})
            .setdefault(target, {})
        )
        metrics[method] = {
            "n": len(ee),
            "rmse": round(float(np.sqrt(np.mean(np.square(ee)))), 8),
            "mae": round(float(np.mean(np.abs(ee))), 8),
        }
    for study in summary.values():
        for split in study.values():
            by_target = split["targets"]
            split["mean_normalized_rmse"] = {
                method: round(
                    float(
                        np.mean(
                            [
                                t[method]["rmse"] / t["mean"]["rmse"]
                                for t in by_target.values()
                                if t["mean"]["rmse"] > 0
                            ]
                        )
                    ),
                    6,
                )
                for method in METHODS
            }
    (dest / "metrics.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    transfer_v3.benchmark(dest)
    return summary


def predict_endpoints(case, methods=("recipe_ridge", "assay_ridge", "v3_full")):
    """All-data exploratory readout for a recipe under one study protocol.

    Not used for scoring. Caller supplies formulation and replacement share,
    never measured endpoint values. A novel recipe may be outside the data span.
    """
    if not 0 <= case.percent <= 100 or not methods or set(methods) - set(METHODS):
        raise ValueError("Invalid replacement percentage or method")
    cases, targets = load_cases()
    train = [k for k, c in cases.items() if c.study == case.study]
    if not train:
        raise ValueError("Unknown calibration study")
    x = {k: describe(cases[k]) for k in train}
    q = describe(case)
    outputs = {}
    for target in FEATURES:
        available = [k for k in train if target in targets[k]]
        if len(available) < 2:
            continue
        outputs[target] = {
            method: fold(
                [x[k] for k in available],
                [targets[k][target] for k in available],
                q,
                target,
                method,
            )
            for method in methods
        }
    comp = np.array([x[k]["recipe_ridge"] for k in train])
    query = q["recipe_ridge"]
    return {
        "study": case.study,
        "calibration_cases": train,
        "predictions": outputs,
        "warnings": [
            "All-data exploration; no claim of accuracy for novel recipes.",
            "Instrument endpoints and process are study-specific. Use matching protocols.",
            "Readouts are trained on small retrospective datasets; see held-out errors.",
            "Recipe composition outside training range"
            if (
                np.any(query < comp.min(axis=0) - 1e-8)
                or np.any(query > comp.max(axis=0) + 1e-8)
            )
            else "Composition inside marginal ranges does not establish validation.",
        ],
    }
