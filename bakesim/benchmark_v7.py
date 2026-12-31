"""Frozen retrospective v7 comparison; no cooked endpoint fitting."""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np

from .benchmark_v5 import aggregate, record
from .benchmark_v6 import pred
from .formulations_v7 import BLEND_ASSAYS, CATALOG_V7, inputs
from .materials import ROOT
from .mechanics import simulate
from .physics_v5 import ALL, MEASURED, simulate_v5
from .physics_v6 import simulate_v6
from .physics_v7 import ALL_V7, simulate_v7

PRIMARY = {
    "bran": ("specific_volume_ml_g", "loss_pct"),
    "thistle": ("specific_volume_ml_g", "loss_pct"),
    "legume": ("volume_ml", "loss_g", "moisture_pct"),
    "millet": ("height_mm", "diameter_cm"),
}
ARMS = (
    "v4",
    "v5",
    "v5_minus_bubbles",
    "v6",
    "v7",
    "minus_multiphase",
    "minus_gelation",
    "minus_microstructure",
    "minus_adaptive",
)


def targets():
    with (ROOT / "endpoints_v7.csv").open() as f:
        return {
            r.pop("key"): {k: float(v) for k, v in r.items() if v}
            for r in csv.DictReader(f)
        }


def case_run(item):
    key, c, bound, extra, assay = item
    # Older reference solver step = one second, avoiding known 2s pancake sensitivity.
    kwargs = {"catalog": CATALOG_V7, "step_s": 1.0}
    old = {k: v for k, v in extra.items() if k != "cold_reaction_fraction"}
    s = {}
    s["v4"] = simulate(c.grams, c.process, MEASURED, thermal=bound, **kwargs)
    s["v5"] = simulate_v5(c.grams, c.process, boundary=bound, **old, **kwargs)
    s["v5_minus_bubbles"] = simulate_v5(
        c.grams,
        c.process,
        boundary=bound,
        modules=replace(ALL, bubbles=False),
        **old,
        **kwargs,
    )
    s["v6"] = simulate_v6(c.grams, c.process, boundary=bound, **extra, **kwargs)
    new = dict(
        catalog=CATALOG_V7,
        step_s=4.0,
        starch_assays=BLEND_ASSAYS,
        boundary=bound,
        **extra,
    )
    s["v7"] = simulate_v7(c.grams, c.process, **new)
    for mod in ("multiphase", "gelation", "microstructure", "adaptive"):
        s["minus_" + mod] = simulate_v7(
            c.grams, c.process, modules=replace(ALL_V7, **{mod: False}), **new
        )
    if assay is not None:
        s["v6_assays"] = simulate_v6(
            c.grams, c.process, boundary=bound, assays=assay, **extra, **kwargs
        )
        s["v7_assays"] = simulate_v7(c.grams, c.process, assays=assay, **new)
    ledger = {}
    for arm, v in s.items():
        ledger[arm] = {
            "thermal_residual_J": v["thermal"]["residual_J"],
            "volume_ml": v["final"]["volume_ml"],
            "open_pore_ml": v.get("open_pore_ml", 0),
            "water_loss_g": v["thermal"]["water_loss_g"],
            "co2_dissolved_mol": v["final"].get("co2_dissolved_mol", 0),
            "steam_mol": v["final"].get("steam_mol", 0),
            "gel_latent_J": v["thermal"].get("gel_latent_J", 0),
            "gas_balance": v.get("gas_balance"),
            "numerics": v.get("numerics"),
        }
    return key, {k: pred(v) for k, v in s.items()}, ledger


def run(out, workers=1):
    cs, bs, es, assays, controls = inputs()
    ys = targets()
    assert cs.keys() == ys.keys()
    items = [(key, c, bs[key], es[key], assays[key]) for key, c in cs.items()]
    predictions, ledgers = {}, {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for key, p, l in ex.map(case_run, items):
            print("completed", key, flush=True)
            predictions[key] = p
            ledgers[key] = l
    rows = []
    for key, c in cs.items():
        control = controls[key]
        for t, y in ys[key].items():
            primary = t in PRIMARY[c.study]
            for arm in ARMS:
                val = predictions[key][arm][t]
                record(rows, "raw" if primary else "diagnostic", key, t, arm, y, val)
                if primary and key != control:
                    record(
                        rows,
                        "control_relative",
                        key,
                        t,
                        arm,
                        y,
                        ys[control][t] * val / max(predictions[control][arm][t], 1e-12),
                    )
            if primary and key != control:
                record(
                    rows, "control_relative", key, t, "control_only", y, ys[control][t]
                )
            if primary and assays[key] is not None:
                for arm in ("v6", "v7", "v6_assays", "v7_assays"):
                    val = predictions[key][arm][t]
                    record(rows, "assay_raw", key, t, arm, y, val)
                    if key != control:
                        record(
                            rows,
                            "assay_relative",
                            key,
                            t,
                            arm,
                            y,
                            ys[control][t]
                            * val
                            / max(predictions[control][arm][t], 1e-12),
                        )
                if key != control:
                    record(
                        rows,
                        "assay_relative",
                        key,
                        t,
                        "control_only",
                        y,
                        ys[control][t],
                    )
    result = {"metrics": aggregate(rows), "ledger": ledgers}
    for mode in ("raw", "control_relative"):
        sr = [r for r in rows if r["mode"] == mode]
        refs = ("v4", "v5", "v5_minus_bubbles", "v6") + (
            ("control_only",) if mode == "control_relative" else ()
        )
        d = {}
        for ref in refs:
            ss = [r for r in sr if r["arm"] in (ref, "v7")]
            keys = sorted({r["key"] for r in ss})
            gains = []
            for key in keys:
                m = aggregate([r for r in ss if r["key"] != key])[mode]
                gains.append(
                    100
                    * (
                        1
                        - m["v7"]["study_balanced_mape_pct"]
                        / max(m[ref]["study_balanced_mape_pct"], 1e-12)
                    )
                )
            wins = sum(
                np.mean([r["ape"] for r in ss if r["arm"] == "v7" and r["key"] == key])
                < np.mean([r["ape"] for r in ss if r["arm"] == ref and r["key"] == key])
                for key in keys
            )
            d[ref] = {
                "cases": len(keys),
                "wins": int(wins),
                "remove_one_gain_range_pct": [min(gains), max(gains)],
            }
        result.setdefault("influence", {})[mode] = d
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "predictions.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (out / "metrics.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="results/v07")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    run(args.out, args.workers)
