"""Frozen retrospective test: raw predictions, control ratios, held-out readout."""

import argparse
import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from .benchmark_v4 import physical_features
from .fit import ridge
from .formulations_v5 import CATALOG_V5, inputs
from .materials import ROOT
from .mechanics import simulate
from .physics_v5 import ALL, MEASURED, simulate_v5

ABLATIONS = {
    "v5": ALL,
    **{
        "minus_" + k: replace(ALL, **{k: False})
        for k in ("rheology", "bubbles", "spatial", "proteins")
    },
}
RAW = (
    "height_mm",
    "diameter_cm",
    "specific_volume_ml_g",
    "loss_pct",
    "moisture_pct",
    "density_g_ml",
    "K_Pa_sn",
    "n",
)
FEATURES = {
    "height_mm": ("log_height", "log_volume", "log_cold_eta", "pore"),
    "diameter_cm": ("log_diameter", "log_cold_eta", "gluten", "bound"),
    "specific_volume_ml_g": ("log_volume", "pore", "density", "loss"),
    "loss_pct": ("loss", "bound", "moisture"),
    "moisture_pct": ("moisture", "bound", "loss"),
    "density_g_ml": ("density", "foam", "bound"),
    "K_Pa_sn": ("log_K", "log_cold_eta", "bound"),
    "n": ("cold_n", "bound"),
    "pore_area_pct": ("pore", "density", "foam"),
    "hardness_N": ("log_hardness", "log_hot_eta", "pore", "moisture"),
    "springiness": ("log_hardness", "gluten", "pore", "heat_strength"),
    "cohesiveness": ("log_hardness", "gluten", "pore", "heat_strength"),
    "Gp_Pa": ("log_cold_eta", "log_K", "gluten"),
    "Gpp_Pa": ("log_cold_eta", "log_K", "gluten"),
}


def outcomes():
    with (ROOT / "endpoints_v5.csv").open() as f:
        return {
            r.pop("key"): {k: float(v) for k, v in r.items() if v}
            for r in csv.DictReader(f)
        }


def direct(s):
    return {
        "height_mm": s["final"]["height_mm"],
        "diameter_cm": s["final"]["diameter_cm"],
        "specific_volume_ml_g": s["specific_volume_ml_g"],
        "loss_pct": s["loss_pct"],
        "moisture_pct": s["final_moisture_pct"],
        "density_g_ml": s["initial_density_g_ml"],
        "K_Pa_sn": s["cold_K_proxy"],
        "n": s["cold_n_proxy"],
        "pore_area_pct": 100 * s["pore_fraction"],
    }


def material_features(c, s):
    p = s["profile"]
    return [
        p[k]
        for k in (
            "water",
            "protein",
            "fat",
            "starch",
            "fiber",
            "uptake",
            "foam",
            "foam_stability",
            "gluten",
        )
    ] + [c.percent / 100]


def record(rows, mode, key, target, arm, y, pred):
    rows.append(
        {
            "mode": mode,
            "study": key.split(":")[0],
            "key": key,
            "target": target,
            "arm": arm,
            "observed": float(y),
            "predicted": float(pred),
            "ape": float(abs(pred - y) / abs(y)),
        }
    )


def aggregate(rows):
    # Equal endpoint within case, equal case within study, equal study overall.
    result = {}
    for mode in sorted({r["mode"] for r in rows}):
        result[mode] = {}
        for arm in sorted({r["arm"] for r in rows if r["mode"] == mode}):
            subset = [r for r in rows if r["mode"] == mode and r["arm"] == arm]
            study = {}
            for name in sorted({r["study"] for r in subset}):
                sr = [r for r in subset if r["study"] == name]
                case = {
                    k: float(np.mean([r["ape"] for r in sr if r["key"] == k]))
                    for k in sorted({r["key"] for r in sr})
                }
                study[name] = {
                    "mape_pct": 100 * float(np.mean(list(case.values()))),
                    "cases": len(case),
                    "predictions": len(sr),
                }
            result[mode][arm] = {
                "study_balanced_mape_pct": float(
                    np.mean([x["mape_pct"] for x in study.values()])
                ),
                "studies": study,
                "predictions": len(subset),
            }
    return result


def influence(rows, mode="control_relative"):
    # Leave one paired formulation out of aggregate; not a significance test.
    sr = [r for r in rows if r["mode"] == mode and r["arm"] in {"v4", "v5"}]
    keys = sorted({r["key"] for r in sr})
    gains = {}
    for key in keys:
        a = aggregate([r for r in sr if r["key"] != key])[mode]
        gains[key] = (
            1 - a["v5"]["study_balanced_mape_pct"] / a["v4"]["study_balanced_mape_pct"]
        )
    per = {}
    for key in keys:
        errs = {
            arm: np.mean([r["ape"] for r in sr if r["arm"] == arm and r["key"] == key])
            for arm in ("v4", "v5")
        }
        per[key] = float(errs["v4"] - errs["v5"])
    return {
        "leave_one_gain_range_pct": [
            100 * min(gains.values()),
            100 * max(gains.values()),
        ],
        "per_case_gain_fraction": per,
        "case_wins": sum(v > 0 for v in per.values()),
        "cases": len(keys),
    }


def run(out):
    cases, bounds, extras = inputs()
    y = outcomes()
    assert cases.keys() == y.keys()
    sims = {}
    for key, c in cases.items():
        print("simulate", key, flush=True)
        sims[key] = {
            "v4": simulate(
                c.grams, c.process, MEASURED, catalog=CATALOG_V5, thermal=bounds[key]
            )
        }
        for name, modules in ABLATIONS.items():
            sims[key][name] = simulate_v5(
                c.grams,
                c.process,
                boundary=bounds[key],
                modules=modules,
                catalog=CATALOG_V5,
                **extras[key],
            )
    rows = []
    features = {
        key: {arm: physical_features(s) for arm, s in bundle.items()}
        for key, bundle in sims.items()
    }
    for key, c in cases.items():
        control = next(
            k for k, v in cases.items() if v.study == c.study and v.family == "control"
        )
        for target, obs in y[key].items():
            if target in RAW or target == "pore_area_pct":
                mode = "raw" if target in RAW else "pore_proxy_raw"
                for arm, s in sims[key].items():
                    record(rows, mode, key, target, arm, obs, direct(s)[target])
                    if key != control:
                        # Independent measured control only; target not used.
                        pred = (
                            y[control][target]
                            * direct(s)[target]
                            / max(direct(sims[control][arm])[target], 1e-12)
                        )
                        record(
                            rows,
                            "control_relative"
                            if target in RAW
                            else "pore_proxy_relative",
                            key,
                            target,
                            arm,
                            obs,
                            pred,
                        )
                if key != control and target in RAW:
                    record(
                        rows,
                        "control_relative",
                        key,
                        target,
                        "control_only",
                        obs,
                        y[control][target],
                    )
            if key == control:
                continue
            train = [
                k
                for k, v in cases.items()
                if v.study == c.study
                and k != key
                and target in y[k]
                and (v.family != c.family or c.study == "cricket")
            ]
            values = [y[k][target] for k in train]
            arms = ["mean", "recipe_assay_ridge", *sims[key]]
            for arm in arms:
                if arm == "mean":
                    pred = np.mean(values)
                else:

                    def feat(k, arm=arm, target=target):
                        if arm == "recipe_assay_ridge":
                            return material_features(cases[k], sims[k]["v4"])
                        return [features[k][arm][f] for f in FEATURES[target]]

                    pred = ridge([feat(k) for k in train], values, feat(key))
                pred = np.clip(
                    pred,
                    0,
                    1 if target in {"springiness", "cohesiveness", "n"} else np.inf,
                )
                record(rows, "heldout_readout", key, target, arm, obs, pred)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "predictions.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    metrics = aggregate(rows)
    details = {
        "metrics": metrics,
        "influence": {
            m: influence(rows, m)
            for m in ("raw", "control_relative", "heldout_readout")
        },
        "ledger": {
            key: {
                arm: {
                    "heat_residual_J": float(s["thermal"]["residual_J"]),
                    "height_mm": float(s["final"]["height_mm"]),
                    "temperature_C": float(s["final"]["temp_C"]),
                }
                for arm, s in bundle.items()
            }
            for key, bundle in sims.items()
        },
    }
    (out / "metrics.json").write_text(
        json.dumps(details, indent=2, sort_keys=True) + "\n"
    )
    return details


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="results/v05")
    args = parser.parse_args()
    run(args.out)
