"""Post hoc diagnostics of frozen v0.4 prediction rows; no model refitting."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

ARMS = (
    "mean",
    "recipe_ridge",
    "v3_physics",
    "assay_ridge",
    "v4_measured",
    "v4_thermal",
)


def summary(rows, study, split, excluded, bootstrap=False):
    selected = [
        r
        for r in rows
        if r["study"] == study and r["split"] == split and r["method"] in ARMS
    ]
    cases = sorted({r["case"] for r in selected})
    targets = sorted({r["target"] for r in selected})
    values = {
        (r["method"], r["case"], r["target"]): (
            float(r["actual"]),
            float(r["prediction"]),
        )
        for r in selected
    }
    y = np.array([[values[(ARMS[0], c, t)][0] for t in targets] for c in cases])
    sd = y.std(axis=0)
    errors = {
        arm: np.array(
            [
                [values[(arm, c, t)][1] - values[(arm, c, t)][0] for t in targets]
                for c in cases
            ]
        )
        / sd
        for arm in ARMS
    }
    keep = [i for i, c in enumerate(cases) if c != excluded]

    def score(e):
        return round(float(np.sqrt(np.mean(e**2, axis=0)).mean()), 8)

    result = {
        "excluded": excluded,
        "cases": cases,
        "normalizers": dict(zip(targets, sd.tolist(), strict=True)),
        "scores": {
            a: {"all": score(errors[a]), "without_case": score(errors[a][keep])}
            for a in ARMS
        },
    }
    if bootstrap:
        # Fixed-fold errors are paired by cultivar. This is a rough sensitivity
        # interval rather than a formal independent-sample confidence interval.
        i = np.random.default_rng(0).integers(0, len(cases), (10000, len(cases)))
        sampled = {
            a: np.sqrt(np.mean(e[i] ** 2, axis=1)).mean(axis=1)
            for a, e in errors.items()
        }
        result["paired_bootstrap"] = {
            "resamples": 10000,
            "seed": 0,
            "v4_minus_comparator_95pct": {
                a: np.quantile(
                    sampled["v4_measured"] - sampled[a], [0.025, 0.975]
                ).tolist()
                for a in ("mean", "v3_physics", "assay_ridge")
            },
        }
    return result


def raw_diagnostics(rows, study, split, target):
    result = {}
    for arm in ("raw_v3_physics", "raw_v4_measured", "raw_v4_thermal"):
        actual, predicted = np.array(
            [
                (float(r["actual"]), float(r["prediction"]))
                for r in rows
                if (r["study"], r["split"], r["target"], r["method"])
                == (study, split, target, arm)
            ]
        ).T
        result[arm] = {
            "rmse": float(np.sqrt(np.mean((predicted - actual) ** 2))),
            "bias": float(np.mean(predicted - actual)),
            "correlation": float(np.corrcoef(actual, predicted)[0, 1]),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--predictions", type=Path, default=Path("results/v04/predictions.csv")
    )
    args = parser.parse_args()
    with args.predictions.open() as f:
        rows = list(csv.DictReader(f))
    print(
        json.dumps(
            {
                "warning": "Post hoc; no refit, fixed normalizers, bootstrap ignores fold dependence.",
                "cho": summary(
                    rows, "cho", "cultivar", "cho:Joongmo2008", bootstrap=True
                ),
                "pea": summary(rows, "pea", "level", "pea:20"),
                "raw_pea_stack_mass_g": raw_diagnostics(
                    rows, "pea", "level", "stack_mass_g"
                ),
                "raw_cho_diameter_mm": raw_diagnostics(
                    rows, "cho", "cultivar", "diameter_mm"
                ),
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
