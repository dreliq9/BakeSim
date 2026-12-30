"""Study replication targets, group holdouts and simple comparison predictors."""

import csv
import json
from pathlib import Path

import numpy as np

from .fit import features, identify, ridge, transfer
from .materials import ROOT, study_mix
from .model import TIMES, predict


def data():
    with open(ROOT / "rheology.csv") as f:
        viscosity = {r["flour"]: float(r["viscosity_Pa_s"]) for r in csv.DictReader(f)}
    rows = {k: [] for k in viscosity}
    with open(ROOT / "observations.csv") as f:
        for r in csv.DictReader(f):
            rows[r["flour"]].append(
                [int(r["seconds"]), float(r["surface_C"]), float(r["loss_pct"])]
            )
    for name, series in rows.items():
        if (
            not np.array_equal(np.array(series)[:, 0], TIMES)
            or not np.isfinite(series).all()
        ):
            raise ValueError(f"Bad series for {name}")
    return {k: np.array(v)[:, 1:] for k, v in rows.items()}, viscosity


def fold(train, query, viscosity):
    """No test observations are passed to this function."""
    if query in train or not train:
        raise ValueError("Invalid split")
    y = np.array(list(train.values()))
    comp = study_mix(query)
    logs = [identify(study_mix(k), v) for k, v in train.items()]
    result = {"mean": y.mean(axis=0)}
    for label, v in [("recipe", {}), ("viscosity", viscosity)]:
        x = [features(study_mix(k), v.get(k)) for k in train]
        q = features(comp, v.get(query))
        result[label + "_ridge"] = ridge(x, y.reshape(len(y), -1), q).reshape(-1, 2)
        result[label + "_physics"] = predict(comp, transfer(x, logs, q))
    return result


def score(err):
    def pair(values):
        return dict(zip(["surface_C", "loss_pp"], np.round(values, 5).tolist()))

    return {
        "rmse": pair(np.sqrt(np.mean(err**2, axis=(0, 1)))),
        "mae": pair(np.mean(abs(err), axis=(0, 1))),
        "endpoint_mae": pair(np.mean(abs(err[:, -1]), axis=0)),
    }


def benchmark(out):
    obs, vis = data()
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=True)
    summary = {}
    with open(dest / "predictions.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "split",
                "held_out",
                "train",
                "method",
                "seconds",
                "actual_C",
                "actual_loss_pct",
                "pred_C",
                "pred_loss_pct",
            ]
        )
        for split, groups in [
            ("loo", [[k] for k in obs]),
            ("legumes", [["lentil", "chickpea"]]),
        ]:
            errors = {}
            for group in groups:
                train = {k: v for k, v in obs.items() if k not in group}
                for test in group:
                    for method, pred in fold(train, test, vis).items():
                        errors.setdefault(method, {})[test] = pred - obs[test]
                        for t, a, b in zip(TIMES, obs[test], pred, strict=True):
                            w.writerow(
                                [
                                    split,
                                    test,
                                    "|".join(train),
                                    method,
                                    t,
                                    *a,
                                    *np.round(b, 6),
                                ]
                            )
            summary[split] = {}
            for method, group_errors in errors.items():
                metrics = score(np.array(list(group_errors.values())))
                metrics["by_flour"] = {
                    k: score(e[None]) for k, e in group_errors.items()
                }
                summary[split][method] = metrics
                print(split, method, metrics["rmse"], metrics["endpoint_mae"])
    (dest / "metrics.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    return summary
