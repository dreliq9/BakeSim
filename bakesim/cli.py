"""Command line interface. The all-data calibration is for exploration only."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

from . import benchmark_v3, benchmark_v4, development, mechanics, starch
from .benchmark import benchmark, data
from .fit import features, identify, transfer
from .formulations import Case
from .materials import LIBRARY, ROOT, mix, study_mix
from .model import TIMES, Process, solve


def calibrate():
    obs, _ = data()
    return {k: identify(study_mix(k), y).tolist() for k, y in obs.items()}


def simulate(recipe, calibration=None):
    """Accept ingredient weights in grams. Geometry and poured mass are independent."""
    unknown = set(recipe) - {"grams", "process", "viscosity_Pa_s", "seconds"}
    if unknown:
        raise ValueError(f"Unknown fields {unknown}")
    if calibration is None:
        calibration = json.loads((ROOT / "exploration.json").read_text())
    p = Process(**recipe.get("process", {}))
    c = mix(recipe["grams"])
    times = recipe.get("seconds", TIMES)
    _, vis = data()
    eta = recipe.get("viscosity_Pa_s")
    x = np.array(
        [
            features(study_mix(k), vis[k] if eta is not None else None)
            for k in calibration
        ]
    )
    q = features(c, eta)
    params = transfer(x, list(calibration.values()), q)
    notes = []
    reference = np.array([study_mix(k) for k in calibration])
    if np.any(c < reference.min(axis=0) - 1e-8) or np.any(
        c > reference.max(axis=0) + 1e-8
    ):
        notes.append("outside study composition range")
    if np.any(q < x.min(axis=0) - 1e-8) or np.any(q > x.max(axis=0) + 1e-8):
        notes.append("outside transfer feature range")
    if not any(np.allclose(c, r) for r in reference):
        notes.append("unvalidated formulation")
    if p != Process() or max(times) > 240:
        notes.append("unvalidated process")
    states = solve(c, params, times, p)
    if states[:, 1].max() > 100:
        notes.append("surface above 100 C, check model validity")
    return c, params, states, notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    b = sub.add_parser("benchmark")
    b.add_argument("--out", default="results")
    d = sub.add_parser("benchmark-v02")
    d.add_argument("--out", default="results/v02")
    b3 = sub.add_parser("benchmark-v03")
    b3.add_argument("--out", default="results/v03")
    b4 = sub.add_parser("benchmark-v04")
    b4.add_argument("--out", default="results/v04")
    b5 = sub.add_parser("benchmark-v05")
    b5.add_argument("--out", default="results/v05")
    b7 = sub.add_parser("benchmark-v07")
    b7.add_argument("--out", default="results/v07")
    b7.add_argument("--workers", type=int, default=1)
    sub.add_parser("materials-v7")
    m7 = sub.add_parser("simulate-v7")
    m7.add_argument("recipe", type=Path)
    m7.add_argument("--trace", action="store_true")
    m7.add_argument(
        "--disable",
        nargs="*",
        choices=["multiphase", "gelation", "microstructure", "adaptive"],
        default=[],
    )
    b6 = sub.add_parser("benchmark-v06")
    b6.add_argument("--out", default="results/v06")
    sub.add_parser("materials-v6")
    m6 = sub.add_parser("simulate-v6")
    m6.add_argument("recipe", type=Path)
    m6.add_argument("--trace", action="store_true")
    m6.add_argument("--disable", nargs="*", choices=["venting", "thermal"], default=[])
    sub.add_parser("materials-v5")
    m5 = sub.add_parser("simulate-v5")
    m5.add_argument("recipe", type=Path)
    m5.add_argument("--trace", action="store_true")
    m5.add_argument(
        "--disable",
        nargs="*",
        choices=["rheology", "bubbles", "spatial", "proteins"],
        default=[],
    )
    sub.add_parser("materials-v4")
    m4 = sub.add_parser("simulate-v4")
    m4.add_argument("recipe", type=Path)
    m4.add_argument("--thermal", action="store_true")
    m4.add_argument("--trace", action="store_true")
    m3 = sub.add_parser("simulate-v3")
    m3.add_argument("recipe", type=Path)
    m3.add_argument("--trace", action="store_true")
    m3.add_argument("--swap", nargs=2, metavar=("FROM", "TO"))
    m3.add_argument("--percent", type=float, nargs="+")
    pe = sub.add_parser("predict-endpoints-v3")
    pe.add_argument("recipe", type=Path)
    pe.add_argument(
        "--study", required=True, choices=["pulse", "grain", "cake", "dough"]
    )
    pe.add_argument("--replacement", required=True, type=float)
    rc = sub.add_parser("rheology-v3")
    rc.add_argument("recipe", type=Path)
    rc.add_argument("--shear", type=float, nargs="+", default=[10.0, 50.0, 200.0])
    rc.add_argument(
        "--temperature", type=float, nargs="+", default=[25.0, 50.0, 75.0, 90.0]
    )
    rc.add_argument("--omega", type=float, default=1.0)
    sub.add_parser("materials-v3")
    sub.add_parser("calibrate-v2")
    sv = sub.add_parser("simulate-v2")
    sv.add_argument("recipe", type=Path)
    st = sub.add_parser("starch-response")
    st.add_argument("protein", choices=["gluten", "soy", "whey", "ovalbumin"])
    st.add_argument("percent", type=float)
    st.add_argument(
        "--control",
        nargs=3,
        type=float,
        required=True,
        metavar=("PEAK_CP", "ENTHALPY_J_G", "ONSET_C"),
    )
    sub.add_parser("calibrate")
    sub.add_parser("ingredients")
    s = sub.add_parser("simulate")
    s.add_argument("recipe", type=Path)
    s.add_argument("--swap", nargs=2, metavar=("FROM", "TO"))
    s.add_argument(
        "--percent", type=float, nargs="+", help="percent of FROM replaced, by weight"
    )
    args = parser.parse_args()
    if args.command == "benchmark":
        benchmark(args.out)
    elif args.command == "benchmark-v02":
        development.benchmark(args.out)
    elif args.command == "benchmark-v03":
        benchmark_v3.benchmark(args.out)
    elif args.command == "benchmark-v04":
        benchmark_v4.benchmark(args.out)
    elif args.command == "benchmark-v05":
        from .benchmark_v5 import run

        run(args.out)
    elif args.command == "benchmark-v07":
        from .benchmark_v7 import run

        run(args.out, args.workers)
    elif args.command == "materials-v7":
        from dataclasses import asdict

        from .formulations_v7 import BLEND_ASSAYS, CATALOG_V7
        from .gel_v7 import PROTEIN_ASSAYS, STARCH_ASSAYS

        print(
            json.dumps(
                {
                    "ingredients": {k: asdict(v) for k, v in CATALOG_V7.items()},
                    "starch_assays": {
                        k: asdict(v) for k, v in (STARCH_ASSAYS | BLEND_ASSAYS).items()
                    },
                    "protein_gel_onset_C_and_final_Gp_Pa": PROTEIN_ASSAYS,
                },
                indent=2,
            )
        )
    elif args.command == "simulate-v7":
        from dataclasses import replace

        from .closures_v6 import BatterAssays
        from .formulations_v7 import BLEND_ASSAYS, CATALOG_V7
        from .gel_v7 import StarchAssay
        from .physics_v7 import ALL_V7, simulate_v7
        from .thermal_v4 import Boundary

        recipe = json.loads(args.recipe.read_text())
        if set(recipe) - {
            "grams",
            "process",
            "boundary",
            "flip_s",
            "whip_s",
            "assays",
            "cold_reaction_fraction",
            "starch_assays",
            "step_s",
            "cells",
            "tolerance",
            "min_step_s",
        }:
            parser.error("Unknown v7 recipe fields")
        s = simulate_v7(
            recipe["grams"],
            mechanics.Process(**recipe.get("process", {})),
            boundary=Boundary(**recipe.get("boundary", {})),
            modules=replace(ALL_V7, **{k: False for k in args.disable}),
            assays=BatterAssays(**recipe.get("assays", {})),
            catalog=CATALOG_V7,
            starch_assays=BLEND_ASSAYS
            | {k: StarchAssay(**v) for k, v in recipe.get("starch_assays", {}).items()},
            **{
                k: recipe[k]
                for k in (
                    "flip_s",
                    "whip_s",
                    "cold_reaction_fraction",
                    "step_s",
                    "cells",
                    "tolerance",
                    "min_step_s",
                )
                if k in recipe
            },
        )
        if not args.trace:
            s.pop("trace")
        print(json.dumps(s, indent=2, allow_nan=False))
    elif args.command == "benchmark-v06":
        from .benchmark_v6 import run

        run(args.out)
    elif args.command == "materials-v6":
        from dataclasses import asdict

        from .formulations_v6 import CATALOG_V6

        print(json.dumps({k: asdict(v) for k, v in CATALOG_V6.items()}, indent=2))
    elif args.command == "simulate-v6":
        from dataclasses import replace

        from .closures_v6 import BatterAssays
        from .formulations_v6 import CATALOG_V6
        from .physics_v6 import ALL_V6, simulate_v6
        from .thermal_v4 import Boundary

        recipe = json.loads(args.recipe.read_text())
        if set(recipe) - {
            "grams",
            "process",
            "boundary",
            "flip_s",
            "whip_s",
            "assays",
            "cold_reaction_fraction",
        }:
            parser.error("Unknown v6 recipe fields")
        s = simulate_v6(
            recipe["grams"],
            mechanics.Process(**recipe.get("process", {})),
            boundary=Boundary(**recipe.get("boundary", {})),
            modules=replace(ALL_V6, **{k: False for k in args.disable}),
            assays=BatterAssays(**recipe.get("assays", {})),
            catalog=CATALOG_V6,
            flip_s=recipe.get("flip_s"),
            whip_s=recipe.get("whip_s", 0.0),
            cold_reaction_fraction=recipe.get("cold_reaction_fraction", 0.25),
        )
        if not args.trace:
            s.pop("trace")
        print(json.dumps(s, indent=2, allow_nan=False))
    elif args.command == "materials-v5":
        from dataclasses import asdict

        from .formulations_v5 import CATALOG_V5

        print(json.dumps({k: asdict(v) for k, v in CATALOG_V5.items()}, indent=2))
    elif args.command == "simulate-v5":
        from dataclasses import replace

        from .formulations_v5 import CATALOG_V5
        from .physics_v5 import ALL, simulate_v5
        from .thermal_v4 import Boundary

        recipe = json.loads(args.recipe.read_text())
        if set(recipe) - {"grams", "process", "boundary", "flip_s", "whip_s"}:
            parser.error("Unknown v5 recipe fields")
        s = simulate_v5(
            recipe["grams"],
            mechanics.Process(**recipe.get("process", {})),
            boundary=Boundary(**recipe.get("boundary", {})),
            modules=replace(ALL, **{k: False for k in args.disable}),
            catalog=CATALOG_V5,
            flip_s=recipe.get("flip_s"),
            whip_s=recipe.get("whip_s", 0.0),
        )
        if not args.trace:
            s.pop("trace")
        print(json.dumps(s, indent=2, allow_nan=False))
    elif args.command == "materials-v4":
        from dataclasses import asdict

        from .materials_v4 import CATALOG_V4

        print(json.dumps({k: asdict(v) for k, v in CATALOG_V4.items()}, indent=2))
    elif args.command == "simulate-v4":
        from .materials_v4 import CATALOG_V4
        from .thermal_v4 import Boundary

        recipe = json.loads(args.recipe.read_text())
        if set(recipe) - {"grams", "process", "boundary"} or (
            "boundary" in recipe and not args.thermal
        ):
            parser.error(
                "v4 requires grams; process optional; boundary requires --thermal"
            )
        process = recipe.get("process", {})
        proc = mechanics.Process(**process)
        thermal = None
        if args.thermal:
            given = recipe.get("boundary", {})
            thermal = Boundary(**given)
            if thermal.oven and "plate_C" in given and thermal.plate_C != thermal.air_C:
                parser.error("oven mode heats both faces at air_C; omit plate_C")
        s = mechanics.simulate(
            recipe["grams"],
            proc,
            benchmark_v4.MEASURED,
            catalog=CATALOG_V4,
            thermal=thermal,
        )
        ignored = [k for k in ("heating_tau_s", "wet_peak_C") if k in process]
        if thermal is not None and ignored:
            s["warnings"].append(
                "Ignored in thermal mode: "
                + ", ".join(ignored)
                + "; set heating through boundary instead."
            )
        if not args.trace:
            s.pop("trace")
        print(json.dumps(s, indent=2, allow_nan=False))
    elif args.command == "materials-v3":
        from dataclasses import asdict

        print(
            json.dumps({k: asdict(v) for k, v in mechanics.CATALOG.items()}, indent=2)
        )
    elif args.command == "predict-endpoints-v3":
        recipe = json.loads(args.recipe.read_text())
        if set(recipe) - {"grams", "process"} or "process" not in recipe:
            parser.error(
                "Endpoint prediction requires grams and explicit source-compatible process"
            )
        case = Case(
            args.study,
            "candidate",
            "candidate",
            args.replacement,
            recipe["grams"],
            mechanics.Process(**recipe["process"]),
        )
        print(
            json.dumps(benchmark_v3.predict_endpoints(case), indent=2, allow_nan=False)
        )
    elif args.command == "rheology-v3":
        recipe = json.loads(args.recipe.read_text())
        if set(recipe) - {"grams", "process"}:
            parser.error("v3 requires grams and optional mechanics process")
        proc = mechanics.Process(**recipe.get("process", {}))
        print(
            json.dumps(
                {
                    "warning": "Engineering proxies, not calibrated rheometer data",
                    "rows": mechanics.rheology_curve(
                        recipe["grams"],
                        proc,
                        shear_rates=args.shear,
                        temperatures=args.temperature,
                        frequency_rad_s=args.omega,
                    ),
                },
                indent=2,
                allow_nan=False,
            )
        )
    elif args.command == "simulate-v3":
        recipe = json.loads(args.recipe.read_text())
        if set(recipe) - {"grams", "process"}:
            parser.error("v3 requires grams and optional mechanics process")
        if bool(args.swap) != bool(args.percent):
            parser.error("Supply both --swap and --percent")
        proc = mechanics.Process(**recipe.get("process", {}))
        if args.swap:
            a, b = args.swap
            if a == b or a not in recipe["grams"] or b not in mechanics.CATALOG:
                parser.error("Invalid substitution")
        results = []
        for pct in args.percent or [0]:
            g = recipe["grams"].copy()
            if args.swap:
                if not 0 <= pct <= 100:
                    parser.error("Percent must be 0–100")
                delta = g[a] * pct / 100
                g[a] -= delta
                g[b] = g.get(b, 0) + delta
            result = mechanics.simulate(g, proc)
            if not args.trace:
                result.pop("trace")
            result["replacement_pct"] = pct
            result["grams"] = g
            results.append(result)
        print(
            json.dumps(results if args.swap else results[0], indent=2, allow_nan=False)
        )
    elif args.command == "calibrate-v2":
        print(json.dumps(development.calibrate(), indent=2))
    elif args.command == "simulate-v2":
        print(
            json.dumps(
                development.simulate(json.loads(args.recipe.read_text())), indent=2
            )
        )
    elif args.command == "starch-response":
        result = starch.predict(
            starch.records(), args.protein, args.percent, args.control
        )
        print(
            json.dumps(
                {
                    "prediction": dict(zip(starch.TARGETS, result.tolist())),
                    "warning": "Conditional on matched starch-only control; not a pancake texture model.",
                },
                indent=2,
            )
        )
    elif args.command == "calibrate":
        print(json.dumps(calibrate(), indent=2))
    elif args.command == "ingredients":
        print((ROOT / "ingredients.csv").read_text(), end="")
    else:
        recipe = json.loads(args.recipe.read_text())
        if bool(args.swap) != bool(args.percent):
            parser.error("Supply both --swap and --percent")
        if args.swap:
            a, b = args.swap
            if a == b or a not in recipe["grams"] or b not in LIBRARY:
                parser.error("Invalid ingredient substitution")
            if "viscosity_Pa_s" in recipe:
                parser.error("Measure viscosity separately for each recipe")
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(
            [
                "replacement_pct",
                "batter_protein_pct",
                "seconds",
                "surface_C",
                "loss_pct",
                "mass_g",
                "setting_proxy",
                "flags",
            ]
        )
        for pct in args.percent or [0]:
            candidate = dict(recipe, grams=recipe["grams"].copy())
            if args.swap:
                if not 0 <= pct <= 100:
                    parser.error("Percent must be from 0 to 100")
                g = candidate["grams"]
                amount = g[a] * pct / 100
                g[a] -= amount
                g[b] = g.get(b, 0) + amount
            c, _, states, notes = simulate(candidate)
            mass = Process(**candidate.get("process", {})).mass_g
            for t, (_, surface, lost, setting, _) in zip(
                candidate.get("seconds", TIMES), states, strict=True
            ):
                writer.writerow(
                    [
                        pct,
                        round(c[3] * 100, 3),
                        t,
                        round(surface, 3),
                        round(lost * 1e5 / mass, 3),
                        round(mass - lost * 1000, 3),
                        round(setting, 4),
                        " | ".join(notes),
                    ]
                )
