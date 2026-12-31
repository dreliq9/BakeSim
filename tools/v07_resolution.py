"""Predeclared two-case v7 step refinement diagnostic (temperature gate unchanged)."""

import json
from pathlib import Path

from bakesim.benchmark_v6 import pred
from bakesim.formulations_v7 import BLEND_ASSAYS, CATALOG_V7, inputs
from bakesim.physics_v7 import simulate_v7


def main():
    cases, bounds, extras, _, _ = inputs()
    output = {}
    for key in ("legume:Con", "millet:Control"):
        case = cases[key]
        record = {}
        for name, step, tol in (("benchmark", 4.0, 0.025), ("refined", 2.0, 0.0125)):
            result = simulate_v7(
                case.grams,
                case.process,
                boundary=bounds[key],
                catalog=CATALOG_V7,
                starch_assays=BLEND_ASSAYS,
                step_s=step,
                tolerance=tol,
                **extras[key],
            )
            record[name] = {
                "prediction": pred(result),
                "numerics": result["numerics"],
                "thermal_residual_J": result["thermal"]["residual_J"],
                "gas_balance": result["gas_balance"],
            }
        a, b = (record[arm]["prediction"] for arm in ("benchmark", "refined"))
        record["relative_change_pct"] = {
            field: 100 * (b[field] - value) / max(abs(value), 1e-12)
            for field, value in a.items()
        }
        output[key] = record
    path = Path("results/v07")
    path.mkdir(exist_ok=True, parents=True)
    (path / "resolution.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
