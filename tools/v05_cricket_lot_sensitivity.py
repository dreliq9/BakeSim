"""Post-freeze input-only sensitivity, not a replacement for the primary run."""

import csv
import json
from dataclasses import replace
from pathlib import Path

from bakesim.benchmark_v5 import RAW, aggregate, direct, outcomes, record
from bakesim.formulations_v5 import CATALOG_V5, inputs
from bakesim.mechanics import simulate
from bakesim.physics_v5 import MEASURED, simulate_v5

catalog = CATALOG_V5.copy()
# B24 Table 8: 4.53 carb, 50.89 protein, 23.66 fat, 8.64 fiber, 2.66 ash.
# Moisture by difference (not directly measured); no starch in cricket.
catalog["cricket_powder"] = replace(
    catalog["cricket_powder"],
    water=0.0962,
    protein=0.5089,
    fat=0.2366,
    fiber=0.0864,
    source="B24 Table 8 actual protein/fat/fiber; moisture by difference",
)
cases, bounds, extras = inputs()
y = outcomes()
cases = {k: c for k, c in cases.items() if c.study == "cricket"}
rows = []
control = "cricket:CP"
sims = {}
for key, c in cases.items():
    sims[key] = {
        "v4": direct(
            simulate(c.grams, c.process, MEASURED, catalog=catalog, thermal=bounds[key])
        ),
        "v5": direct(
            simulate_v5(
                c.grams, c.process, catalog=catalog, boundary=bounds[key], **extras[key]
            )
        ),
    }
    for target, obs in y[key].items():
        if target not in RAW:
            continue
        for arm, s in sims[key].items():
            record(rows, "raw", key, target, arm, obs, s[target])
            if key != control:
                record(
                    rows,
                    "control_relative",
                    key,
                    target,
                    arm,
                    obs,
                    y[control][target]
                    * s[target]
                    / max(sims[control][arm][target], 1e-12),
                )
        if key != control:
            record(
                rows,
                "control_relative",
                key,
                target,
                "control_only",
                obs,
                y[control][target],
            )
path = Path("results/v05-cricket-lot")
path.mkdir(parents=True, exist_ok=True)
with (path / "predictions.csv").open("w") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
(path / "metrics.json").write_text(
    json.dumps(aggregate(rows), indent=2, sort_keys=True) + "\n"
)
print(json.dumps(aggregate(rows), indent=2))
