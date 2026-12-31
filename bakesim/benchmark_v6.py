"""No-outcome-fitting frozen v6 validation; recipe-only and assay-assisted arms."""

import argparse
import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from .benchmark_v5 import aggregate, direct, record
from .formulations_v6 import CATALOG_V6, inputs
from .materials import ROOT
from .mechanics import simulate
from .physics_v5 import ALL, MEASURED, simulate_v5
from .physics_v6 import ALL_V6, simulate_v6

PRIMARY = {
    "chickpea": ("volume_ml", "loss_g"),
    "egg": ("specific_volume_ml_g", "loss_pct"),
    "blackrice": ("specific_volume_ml_g", "loss_pct"),
    "sorghum": ("height_mm", "diameter_cm", "moisture_pct"),
}
ARMS = ("v4", "v5", "v5_minus_bubbles", "v6", "v6_minus_vent", "v6_minus_thermal")


def load_targets():
    with (ROOT / "endpoints_v6.csv").open() as f:
        return {
            r.pop("key"): {k: float(v) for k, v in r.items() if v}
            for r in csv.DictReader(f)
        }


def pred(s):
    return {
        **direct(s),
        "volume_ml": s["final"]["volume_ml"],
        "loss_g": s["final"]["total_loss_g"],
    }


def run(out):
    cases, bounds, extras, assays, controls = inputs()
    ys = load_targets()
    assert cases.keys() == ys.keys()
    predictions, ledgers = {}, {}
    for key, c in cases.items():
        print("simulate", key, flush=True)
        more = extras[key].copy()
        old = {k: v for k, v in more.items() if k != "cold_reaction_fraction"}
        arg = {"catalog": CATALOG_V6, "step_s": 2.0}
        s = {
            "v4": simulate(c.grams, c.process, MEASURED, thermal=bounds[key], **arg),
            "v5": simulate_v5(c.grams, c.process, boundary=bounds[key], **arg, **old),
            "v5_minus_bubbles": simulate_v5(
                c.grams,
                c.process,
                boundary=bounds[key],
                modules=replace(ALL, bubbles=False),
                **arg,
                **old,
            ),
            "v6": simulate_v6(c.grams, c.process, boundary=bounds[key], **arg, **more),
            "v6_minus_vent": simulate_v6(
                c.grams,
                c.process,
                boundary=bounds[key],
                modules=replace(ALL_V6, venting=False),
                **arg,
                **more,
            ),
            "v6_minus_thermal": simulate_v6(
                c.grams,
                c.process,
                boundary=bounds[key],
                modules=replace(ALL_V6, thermal=False),
                **arg,
                **more,
            ),
        }
        if assays[key] is not None:
            s["v6_assays"] = simulate_v6(
                c.grams,
                c.process,
                boundary=bounds[key],
                assays=assays[key],
                **arg,
                **more,
            )
        predictions[key] = {arm: pred(v) for arm, v in s.items()}
        ledgers[key] = {
            arm: {
                "thermal_residual_J": v["thermal"]["residual_J"],
                "volume_ml": v["final"]["volume_ml"],
                "open_pore_ml": v.get("open_pore_ml", 0.0),
                "water_loss_g": v["thermal"]["water_loss_g"],
                "warning": [w for w in v["warnings"] if "Measured density" in w],
            }
            for arm, v in s.items()
        }
    rows = []
    for key, c in cases.items():
        control = controls[key]
        for target, y in ys[key].items():
            primary = target in PRIMARY[c.study]
            for arm in ARMS:
                value = predictions[key][arm][target]
                record(
                    rows, "raw" if primary else "diagnostic", key, target, arm, y, value
                )
                if key != control and primary:
                    relative = (
                        ys[control][target]
                        * value
                        / max(predictions[control][arm][target], 1e-12)
                    )
                    record(rows, "control_relative", key, target, arm, y, relative)
            if key != control and primary:
                record(
                    rows,
                    "control_relative",
                    key,
                    target,
                    "control_only",
                    y,
                    ys[control][target],
                )
            if primary and assays[key] is not None:
                # Paired comparison: same 19 cases, endpoints never supplied as inputs.
                for arm in (*ARMS, "v6_assays"):
                    record(
                        rows,
                        "assay_subset",
                        key,
                        target,
                        arm,
                        y,
                        predictions[key][arm][target],
                    )
                    if key != control:
                        relative = (
                            ys[control][target]
                            * predictions[key][arm][target]
                            / max(predictions[control][arm][target], 1e-12)
                        )
                        record(rows, "assay_relative", key, target, arm, y, relative)
                if key != control:
                    record(
                        rows,
                        "assay_relative",
                        key,
                        target,
                        "control_only",
                        y,
                        ys[control][target],
                    )
    result = {"metrics": aggregate(rows), "ledger": ledgers}
    # Fixed case removal influence for v6 vs v5 and best prior ablation.
    for mode in ("raw", "control_relative"):
        sr = [
            r
            for r in rows
            if r["mode"] == mode and r["arm"] in {"v5", "v6", "v5_minus_bubbles"}
        ]
        keys = sorted({r["key"] for r in sr})
        x = {}
        for ref in ("v5", "v5_minus_bubbles"):
            values = []
            for key in keys:
                m = aggregate([r for r in sr if r["key"] != key])[mode]
                values.append(
                    100
                    * (
                        1
                        - m["v6"]["study_balanced_mape_pct"]
                        / m[ref]["study_balanced_mape_pct"]
                    )
                )
            wins = sum(
                np.mean([r["ape"] for r in sr if r["key"] == key and r["arm"] == "v6"])
                < np.mean([r["ape"] for r in sr if r["key"] == key and r["arm"] == ref])
                for key in keys
            )
            x[ref] = {
                "leave_one_gain_range_pct": [min(values), max(values)],
                "case_wins": int(wins),
                "cases": len(keys),
            }
        result.setdefault("influence", {})[mode] = x
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "predictions.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (out / "metrics.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n"
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="results/v06")
    run(parser.parse_args().out)
