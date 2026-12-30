"""Replay v0.2 comparisons. Every fold passes training outcomes only."""

import csv
import json
from math import pi
from pathlib import Path

import numpy as np

from . import physics_v2 as v2
from . import starch
from .benchmark import data, fold, score
from .fit import features, identify, ridge, transfer
from .materials import ROOT, mix, study_mix
from .model import TIMES, Process, predict
from .viscosity import estimate


def new_fold(train, query, train_vis, query_vis=None):
    if query in train or set(train) != set(train_vis):
        raise ValueError("Invalid training split")
    c = study_mix(query)
    y = np.array(list(train.values()))
    comps = [study_mix(k) for k in train]
    eta = estimate(comps, [train_vis[k] for k in train], c)
    x = [features(cc, train_vis[k]) for cc, k in zip(comps, train, strict=True)]
    q = features(c, eta)
    out = {
        "estimated_eta_ridge": ridge(x, y.reshape(len(y), -1), q).reshape(-1, 2),
        "estimated_eta_physics": predict(
            c,
            transfer(x, [identify(cc, yy) for cc, yy in zip(comps, y, strict=True)], q),
        ),
    }
    logs = [v2.identify(v2.study_recipe(k), train[k]) for k in train]
    out["v2_recipe"] = v2.predict(
        v2.study_recipe(query),
        transfer([features(cc) for cc in comps], logs, features(c)),
    )
    out["v2_estimated_eta"] = v2.predict(v2.study_recipe(query), transfer(x, logs, q))
    if query_vis is not None:
        out["v2_measured_eta"] = v2.predict(
            v2.study_recipe(query), transfer(x, logs, features(c, query_vis))
        )
    return eta, out


def _csv(path, header, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def pancake(out):
    obs, vis = data()
    summary, rows, etas = {}, [], []
    for split, groups in [
        ("loo", [[k] for k in obs]),
        ("legumes", [["lentil", "chickpea"]]),
    ]:
        errors, eta_errors = {}, []
        for group in groups:
            train = {k: v for k, v in obs.items() if k not in group}
            train_vis = {k: vis[k] for k in train}
            for test in group:
                base = fold(train, test, {**train_vis, test: vis[test]})
                eta, new = new_fold(train, test, train_vis, vis[test])
                mean = np.exp(np.mean(np.log(list(train_vis.values()))))
                eta_errors.append(np.log([mean / vis[test], eta / vis[test]]))
                etas.append(
                    [
                        split,
                        test,
                        "|".join(train),
                        vis[test],
                        round(mean, 6),
                        round(eta, 6),
                    ]
                )
                for method, pred in {**base, **new}.items():
                    errors.setdefault(method, {})[test] = pred - obs[test]
                    for t, a, b in zip(TIMES, obs[test], pred, strict=True):
                        rows.append(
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
        for name, ee in errors.items():
            metrics = score(np.array(list(ee.values())))
            metrics["by_flour"] = {k: score(e[None]) for k, e in ee.items()}
            summary[split][name] = metrics
        summary[split]["viscosity"] = dict(
            zip(
                ["geomean_log_rmse", "recipe_log_rmse"],
                np.round(
                    np.sqrt(np.mean(np.array(eta_errors) ** 2, axis=0)), 6
                ).tolist(),
            )
        )
    _csv(
        out / "predictions.csv",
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
        ],
        rows,
    )
    _csv(
        out / "viscosity_predictions.csv",
        ["split", "held_out", "train", "actual_Pa_s", "geomean_Pa_s", "estimated_Pa_s"],
        etas,
    )
    return summary


def starch_test(out):
    rows, results = [], {}
    records = starch.records()
    for level, split in [(20, "interpolation"), (30, "extrapolation")]:
        train = [r for r in records if r[1] != level]
        errors = {}
        for protein, pct, actual, control in records:
            if pct != level:
                continue
            for method in ("none", "pooled", "protein"):
                pred = starch.predict(train, protein, pct, control, method)
                errors.setdefault(method, []).append(pred - actual)
                rows.append(
                    [split, protein, pct, method, *actual, *control, *np.round(pred, 6)]
                )
        results[split] = {
            k: dict(
                zip(
                    starch.TARGETS,
                    np.round(np.sqrt(np.mean(np.array(e) ** 2, axis=0)), 6).tolist(),
                )
            )
            for k, e in errors.items()
        }
    _csv(
        out / "starch_predictions.csv",
        ["split", "protein", "percent", "method"]
        + [
            prefix + k
            for prefix in ("actual_", "control_", "pred_")
            for k in starch.TARGETS
        ],
        rows,
    )
    return results


def external(out):
    obs, _ = data()
    # Fit only wheat from the earlier benchmark, never external outcomes.
    p1 = np.exp(identify(study_mix("wheat"), obs["wheat"]))
    p2 = np.exp(v2.identify(v2.study_recipe("wheat"), obs["wheat"]))
    recipe = {"wheat": 25.8, "milk": 53.3, "egg": 20.7, "salt": 0.2}
    targets = {}
    with (ROOT / "transfer2017.csv").open() as f:
        for r in csv.DictReader(f):
            targets.setdefault(int(r["plate_C"]), []).append(
                [int(r["seconds"]), float(r["upper_C"]), float(r["loss_pct"])]
            )
    rows, summary = [], {}
    for thickness in (3.0, 3.5):
        mass = 1110 * pi * (0.09 / 2) ** 2 * thickness  # kg/m³ * m² * mm = grams
        errors = {}
        for plate, series in targets.items():
            series = np.asarray(series)
            if not np.array_equal(series[:, 0], TIMES):
                raise ValueError("Unexpected external time grid")
            actual = series[:, 1:]
            p = Process(
                mass_g=mass,
                diameter_mm=90,
                thickness_mm=thickness,
                plate_C=plate,
                power_W=947 / 4,
                initial_C=25,
                air_C=25,
            )
            for name, pred in {
                "wheat_curve": obs["wheat"],
                "v1": predict(mix(recipe), p1, process=p),
                "v2": v2.predict(recipe, p2, process=p),
            }.items():
                errors.setdefault(name, []).append(pred - actual)
                for t, a, b in zip(TIMES, actual, pred, strict=True):
                    rows.append(
                        [thickness, round(mass, 6), plate, name, t, *a, *np.round(b, 6)]
                    )
        summary[str(thickness)] = {k: score(np.array(e)) for k, e in errors.items()}
    _csv(
        out / "external_predictions.csv",
        [
            "thickness_mm",
            "assumed_mass_g",
            "plate_C",
            "method",
            "seconds",
            "actual_upper_C",
            "actual_loss_pct",
            "pred_upper_C",
            "pred_loss_pct",
        ],
        rows,
    )
    return summary


def benchmark(out="results/v02"):
    dest = Path(out)
    dest.mkdir(parents=True, exist_ok=True)
    summary = {
        "pancake": pancake(dest),
        "starch": starch_test(dest),
        "external": external(dest),
    }
    (dest / "metrics.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    return summary


def calibrate():
    obs, _ = data()
    return {k: v2.identify(v2.study_recipe(k), y).tolist() for k, y in obs.items()}


def simulate(recipe, calibration=None):
    """All-data exploration; recipe viscosity estimate or measured input."""
    unknown = set(recipe) - {"grams", "process", "viscosity_Pa_s", "seconds"}
    if unknown:
        raise ValueError(f"Unknown fields {unknown}")
    if calibration is None:
        calibration = json.loads((ROOT / "exploration_v2.json").read_text())
    c = mix(recipe["grams"])
    _, vis = data()
    comps = [study_mix(k) for k in calibration]
    eta = recipe.get("viscosity_Pa_s")
    estimated = eta is None
    if estimated:
        eta = estimate(comps, [vis[k] for k in calibration], c)
    pars = transfer(
        [features(cc, vis[k]) for cc, k in zip(comps, calibration, strict=True)],
        list(calibration.values()),
        features(c, eta),
    )
    p = Process(**recipe.get("process", {}))
    times = recipe.get("seconds", TIMES)
    states = v2.solve(recipe["grams"], pars, times, p)
    return {
        "viscosity_Pa_s": eta,
        "viscosity_source": "recipe estimate" if estimated else "user measurement",
        "transport_coefficients": pars.tolist(),
        "warnings": [
            "Experimental model; reaction fractions are proxies, not validated conversions.",
            "Pancake calibration excludes protein-powder substitutions and texture measurements.",
        ]
        + (
            ["Out of calibration composition range"]
            if np.any(c < np.min(comps, axis=0) - 1e-8)
            or np.any(c > np.max(comps, axis=0) + 1e-8)
            else []
        )
        + (["Unvalidated process"] if p != Process() or max(times) > 240 else []),
        "series": [
            {
                "seconds": float(t),
                "surface_C": float(s[1]),
                "loss_pct": float(s[2] * 1e5 / p.mass_g),
                "starch_proxy": float(s[3]),
                "protein_proxy": float(s[4]),
            }
            for t, s in zip(times, states, strict=True)
        ],
    }
