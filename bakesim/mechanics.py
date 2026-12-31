"""Composable reduced-order batter mechanics.

The forward model uses a prescribed wet-product temperature history, not an
oven heat-transfer solution. All kinetic, rheological and gas-retention
coefficients are engineering priors. Report proxies and missing assays explicitly.
"""

import csv
from dataclasses import dataclass, replace
from math import exp, isfinite, pi

import numpy as np

from .materials import LIBRARY, ROOT


@dataclass(frozen=True)
class Material:
    kind: str
    water: float
    protein: float
    fat: float
    starch: float
    fiber: float
    whc: float | None = None
    peak_C: float | None = None
    mgc: float | None = None
    foam: float | None = None
    foam_stability: float | None = None
    particle_um: float | None = None
    source: str = "v0.1 composition"
    assumed: tuple = ()
    # Additional assays are opt-in; never silently substitute SRC for WHC.
    dry_gluten: float | None = None
    water_src_pct: float | None = None
    sds_ml: float | None = None
    mix_time_min: float | None = None
    amylose_pct: float | None = None
    rva_peak_rvu: float | None = None
    rva_hold_rvu: float | None = None
    rva_final_rvu: float | None = None
    damaged_starch_pct: float | None = None
    flour_wac: float | None = None
    flour_foam: float | None = None
    flour_mgc: float | None = None

    def __post_init__(self):
        fractions = [self.water, self.protein, self.fat, self.starch, self.fiber]
        if (
            not all(isfinite(x) and 0 <= x <= 1 for x in fractions)
            or sum(fractions) > 1 + 1e-10
        ):
            raise ValueError("Invalid ingredient composition fractions")
        for v in (
            self.whc,
            self.foam,
            self.foam_stability,
            self.peak_C,
            self.mgc,
            self.particle_um,
            self.dry_gluten,
            self.water_src_pct,
            self.sds_ml,
            self.mix_time_min,
            self.amylose_pct,
            self.rva_peak_rvu,
            self.rva_hold_rvu,
            self.rva_final_rvu,
            self.damaged_starch_pct,
            self.flour_wac,
            self.flour_foam,
            self.flour_mgc,
        ):
            if v is not None and (not isfinite(v) or v < 0):
                raise ValueError("Invalid ingredient assay")
        for v in (
            self.mix_time_min,
            self.rva_peak_rvu,
            self.rva_hold_rvu,
            self.rva_final_rvu,
            self.flour_mgc,
        ):
            if v is not None and v <= 0:
                raise ValueError("Assay must be positive")
        if self.dry_gluten is not None and not 0 <= self.dry_gluten <= 1:
            raise ValueError("Dry gluten fraction out of range")
        if (self.mgc is not None and self.mgc <= 0) or (
            self.foam_stability is not None and self.foam_stability > 100
        ):
            raise ValueError("Invalid gelation or stability assay")

    @property
    def other(self):
        return max(
            0.0, 1 - self.water - self.protein - self.fat - self.starch - self.fiber
        )


def _get(row, key):
    return float(row[key]) if row[key] != "" else None


def materials():
    """Lot-specific published assays; missing values remain None."""
    result = {}
    for name, c in LIBRARY.items():
        kind = (
            "wheat"
            if name in {"wheat", "spelt", "gluten"}
            else "flour"
            if name in {"rice", "oats", "lentil", "corn", "chickpea"}
            else "whey"
            if name in {"wpc80", "wpi90"}
            else "egg"
            if name == "egg"
            else "milk"
            if name in {"milk", "mpc85", "mcc88"}
            else "other"
        )
        result[name] = Material(
            kind,
            c[0],
            c[3],
            c[2],
            0.9 * c[5] if kind in {"wheat", "flour"} and name != "gluten" else 0.0,
            c[4],
            assumed=("starch proxy",) if kind in {"wheat", "flour"} else (),
        )
    result["baking_powder"] = Material(
        "leavener", 0, 0, 0, 0, 0, source="engineering idealization"
    )
    # An independently measured WPI pellet result, NOT a true water activity model.
    result["wpi90"] = replace(
        result["wpi90"], whc=0.0, source="TP18.4 + A21 different WPI lot"
    )
    with (ROOT / "materials_v3.csv").open() as f:
        for row in csv.DictReader(f):
            name, kind = row["name"], row["kind"]
            if name in result or not row["source"]:
                raise ValueError("Duplicate or unreferenced ingredient")
            w, p, fat, st, fib = [
                _get(row, k)
                for k in (
                    "water_pct",
                    "protein_pct",
                    "fat_pct",
                    "starch_pct",
                    "fiber_pct",
                )
            ]
            assert p is not None
            flags = []
            # N25 reports dry-basis nonwater composition; T17 wheat likewise.
            if row["source"] == "N25" or name == "dough_wheat":
                assert w is not None
                factor = 1 - w / 100
                p *= factor
                fat = fat * factor if fat is not None else None
                st = st * factor if st is not None else None
                fib = fib * factor if fib is not None else None
            if fat is None:
                fat = 1.0 if kind in {"wheat", "flour"} else 2.0
                flags.append("fat prior")
            if fib is None:
                fib = 2.0 if kind in {"wheat", "flour"} else 0.0
                flags.append("fiber prior")
            if w is None:
                w = min(5.0, max(0.0, 100 - p - fat - fib - (st or 0)))
                flags.append("moisture prior")
            if st is None:
                st = (
                    0.9 * max(0.0, 100 - w - p - fat - fib)
                    if kind in {"wheat", "flour"}
                    else 0.0
                )
                flags.append("starch prior")
            comp = np.array([w, p, fat, st, fib]) / 100
            if comp.sum() > 1:
                comp /= comp.sum()
                flags.append("reported components normalized")
            if name.startswith("cake_"):
                # S18 adjusted the flour/protein blends to 13% moisture.
                comp[1:] *= 0.87 / (1 - comp[0])
                comp[0] = 0.13
                flags.append("13% blend moisture adjustment")
            props = [
                _get(row, k)
                for k in (
                    "whc_g_g",
                    "gel_peak_C",
                    "mgc_pct",
                    "foam_capacity_pct",
                    "foam_stability_pct",
                    "particle_um",
                )
            ]
            result[name] = Material(
                kind,
                *map(float, comp),
                *props,
                source=row["source"],
                assumed=tuple(flags),
            )
    return result


CATALOG = materials()


@dataclass(frozen=True)
class Process:
    duration_s: float = 300.0
    mixing_s: float = 120.0
    initial_C: float = 25.0
    wet_peak_C: float = 98.0
    heating_tau_s: float = 60.0
    pour_ml: float | None = 40.0
    mass_g: float | None = None
    pan_area_cm2: float | None = None
    mechanical_leavening: bool = True
    co2_yield_g_per_g: float = 0.12

    def __post_init__(self):
        xs = [
            self.duration_s,
            self.mixing_s,
            self.initial_C,
            self.wet_peak_C,
            self.heating_tau_s,
            self.co2_yield_g_per_g,
        ]
        if not all(map(isfinite, xs)) or not (
            0 < self.duration_s <= 7200
            and 0 <= self.mixing_s <= 7200
            and 0 < self.heating_tau_s
            and 0 <= self.initial_C <= self.wet_peak_C <= 100
            and 0 <= self.co2_yield_g_per_g <= 0.524
        ):
            raise ValueError("Invalid process")
        if (self.mass_g is None) == (self.pour_ml is None):
            raise ValueError("Supply exactly one of pour_ml and mass_g")
        for x in (self.pour_ml, self.mass_g, self.pan_area_cm2):
            if x is not None and (not isfinite(x) or x <= 0):
                raise ValueError("Invalid mass or geometry")


DEFAULT = Process()


@dataclass(frozen=True)
class Options:
    assays: bool = True
    gluten: bool = True
    rheology: bool = True
    gas: bool = True
    generic_v2: bool = False
    measured: bool = False


FULL = Options()
V2 = Options(False, False, False, False, True)


def fallback(m, name):
    """Unknown measurements get explicitly identified, broad class priors."""
    dry = 1 - m.water
    kind = m.kind
    whc = (
        0.8 * dry
        if kind in {"flour", "wheat"}
        else (
            1.4 * dry
            if kind == "plant"
            else 0.25 * dry
            if kind in {"egg", "whey", "milk"}
            else 0.0
        )
    )
    # Relative laboratory foam capacity (not fraction of batter volume).
    fc = {"egg": 220.0, "whey": 180.0, "plant": 70.0, "milk": 50.0}.get(kind, 10.0)
    fs = {"egg": 70.0, "whey": 65.0, "plant": 60.0, "milk": 60.0}.get(kind, 50.0)
    peak = 65.0
    mgc = {"egg": 10.0, "whey": 12.0, "plant": 16.0}.get(kind, 20.0)
    if name == "gluten":
        whc = 1.5 * dry
    return whc, peak, mgc, fc, fs, 100.0


def profile(grams, options=FULL, catalog=CATALOG):
    if not grams or set(grams) - catalog.keys():
        raise ValueError("Unknown ingredients")
    weights = np.array(list(grams.values()), float)
    if (
        weights.ndim != 1
        or not np.isfinite(weights).all()
        or min(weights) < 0
        or weights.sum() <= 0
    ):
        raise ValueError("Invalid recipe grams")
    amounts = {k: float(v / weights.sum()) for k, v in grams.items() if v > 0}
    water = protein = fat = starch = fiber = uptake = gluten = other_protein = 0.0
    peak_sum = foam = stability = particle = mgc_power = heat_strength = powder = 0.0
    warnings = []
    network_strength = mix_time = damage = rva_peak = rva_hold = rva_final = amylose = (
        0.0
    )
    for name, x in sorted(amounts.items()):
        m = catalog[name]
        water += x * m.water
        protein += x * m.protein
        fat += x * m.fat
        starch += x * m.starch
        fiber += x * m.fiber
        g = (
            x * m.protein * (0.95 if name == "gluten" else 0.8)
            if m.kind == "wheat"
            else 0.0
        )
        if options.measured and m.dry_gluten is not None and m.kind == "wheat":
            # Dry washed gluten includes non-protein residues; cap by actual protein.
            g = x * min(m.dry_gluten, m.protein)
        gluten += g
        if options.measured:
            # Relative, dimensionless transfer factors; not calibrated elastic moduli.
            network_strength += g * (m.sds_ml / 35.0 if m.sds_ml is not None else 1.0)
            mix_time += g * (
                m.mix_time_min * 20 if m.mix_time_min is not None else 60.0
            )
            damage += x * (m.damaged_starch_pct or 0) / 100
            rva_peak += x * m.starch * ((m.rva_peak_rvu or 250.0) / 250.0)
            rva_hold += x * m.starch * ((m.rva_hold_rvu or 150.0) / 150.0)
            rva_final += x * m.starch * ((m.rva_final_rvu or 280.0) / 280.0)
            # Zero amylose is a valid measurement; only None takes the default.
            amylose_pct = 28.0 if m.amylose_pct is None else m.amylose_pct
            amylose += x * m.starch * (amylose_pct / 28.0)
        other_protein += max(0.0, x * m.protein - g)
        props = (m.whc, m.peak_C, m.mgc, m.foam, m.foam_stability, m.particle_um)
        defaults = fallback(m, name)
        a, t, mg, fc, fs, d = [
            v if options.assays and v is not None else dv
            for v, dv in zip(props, defaults, strict=True)
        ]
        if options.assays and m.kind not in {"other", "leavener"}:
            missing = [
                k
                for k, v in zip(
                    (
                        "WHC",
                        "DSC peak",
                        "MGC",
                        "foam",
                        "foam stability",
                        "particle size",
                    ),
                    props,
                    strict=True,
                )
                if v is None
            ]
            if missing or m.assumed:
                warnings.append(
                    f"{name}: priors for " + ", ".join(missing + list(m.assumed))
                )
        if options.measured:
            # SRC has a different protocol from WHC. Transfer a relative demand
            # factor around 60% SRC, not the measured retained mass itself.
            if m.water_src_pct is not None:
                a *= m.water_src_pct / 60.0
            if m.flour_wac is not None:
                a = m.flour_wac  # protocol-specific proxy transfer, not water activity
            if m.flour_foam is not None:
                fc = m.flour_foam
        uptake += x * (0.3 * m.protein + m.fiber if options.generic_v2 else a)
        peak_sum += x * m.starch * t
        foam += x * m.protein * fc / 100
        stability += x * m.protein * fs / 100
        particle += x * (1 - m.water) * d
        mgc_power += (
            x / (m.flour_mgc / 100)
            if options.measured and m.flour_mgc is not None
            else x * m.protein / (mg / 100)
        )
        heat_strength += (
            x
            * m.protein
            * {
                "egg": 1.0,
                "whey": 0.85,
                "plant": 0.35,
                "wheat": 0.25,
                "flour": 0.25,
                "milk": 0.15,
            }.get(m.kind, 0.0)
        )
        powder += x if m.kind == "leavener" else 0.0
    if not 0 < water < 1:
        raise ValueError("Need both water and solids")
    measured_props = {}
    if options.measured:
        measured_props = {
            "network_strength": network_strength / gluten if gluten else 1.0,
            "network_tau_s": mix_time / gluten if gluten else 60.0,
            "damaged_starch": damage,
            "rva_peak_ratio": rva_peak / starch if starch else 1.0,
            "rva_hold_ratio": rva_hold / starch if starch else 1.0,
            "rva_final_ratio": rva_final / starch if starch else 1.0,
            "amylose_ratio": amylose / starch if starch else 1.0,
        }
    return {
        **measured_props,
        "water": water,
        "protein": protein,
        "fat": fat,
        "starch": starch,
        "fiber": fiber,
        "uptake": uptake,
        "gluten": gluten,
        "other_protein": other_protein,
        "gel_peak": (peak_sum / starch if starch else 65.0),
        "foam": foam / max(protein, 1e-12),
        "foam_stability": stability / max(protein, 1e-12),
        "particle_um": particle / (1 - water),
        "gel_power": mgc_power,
        "heat_strength": heat_strength,
        "baking_powder": powder,
        "warnings": warnings,
    }


def _sigmoid(x):
    return 1 / (1 + exp(-max(-50.0, min(50.0, x))))


def hydration(water, demand):
    """Bound-like proxy; WHC is not a literal molecular water partition."""
    if water <= 0:
        return 0.0
    return water * (-np.expm1(-max(0.0, demand) / water))


def rheology(
    p,
    water,
    starch_set,
    protein_set,
    network,
    temp_C,
    shear_s=50.0,
    omega=1.0,
    options=FULL,
):
    """Power-law apparent viscosity and single-mode Maxwell proxy (Pa, Pa.s)."""
    if (
        not isfinite(shear_s)
        or shear_s <= 0
        or not isfinite(omega)
        or omega <= 0
        or water < 0
    ):
        raise ValueError(
            "Positive shear/oscillation frequencies and nonnegative water required"
        )
    bound = hydration(water, 0.35 * p["uptake"] + 0.3 * p["starch"] * starch_set)
    effective = min(0.98, (1 - p["water"] + bound) / max(1e-12, 1 - p["water"] + water))
    if options.measured:
        # RVA peak and holding strength modify starch's structure contribution.
        # Blend in the breakdown regime as the hot set fraction develops.
        paste = (1 - starch_set) * p["rva_peak_ratio"] + starch_set * p[
            "rva_hold_ratio"
        ]
    else:
        paste = 1.0
    structure = (
        p["starch"] * starch_set * paste + p["heat_strength"] * protein_set + network
    )
    n = max(0.25, min(0.95, 1 - 0.8 * effective)) if options.rheology else 1.0
    eta_ref = exp(7 * effective - 3 + (5 * structure if options.rheology else 0.0))
    if options.rheology:
        eta_ref *= exp(-0.023 * (temp_C - 25.0))
    k = eta_ref * 50 ** (1 - n)
    eta = k * shear_s ** (n - 1)
    plateau = 3000 * max(0.0, structure) ** 1.5
    tau = 0.08 + 4 * structure
    wt = omega * tau
    return {
        "K": k,
        "n": n,
        "eta": eta,
        "G_storage": plateau * wt * wt / (1 + wt * wt),
        "G_loss": plateau * wt / (1 + wt * wt) + eta * omega,
        "bound": bound,
        "structure": structure,
    }


def simulate(
    grams, process=DEFAULT, options=FULL, *, step_s=2.0, catalog=CATALOG, thermal=None
):
    """Simulate hydration, shear, network formation, gas balance and geometry.

    State masses are normalized to initial batter mass. Absolute G'/G'' and
    viscosity are proxy values, not calibrated rheometer predictions.
    """
    if not isfinite(step_s) or not 0.1 <= step_s <= 10:
        raise ValueError("step_s must be 0.1–10 seconds")
    p = profile(grams, options, catalog)
    w = p["water"]
    available = w - hydration(w, 0.35 * p["uptake"])
    tau = p.get("network_tau_s", 60.0)
    gluten = (
        p["gluten"]
        * (1 - exp(-process.mixing_s / tau))
        * available
        / (available + 0.5 * p["gluten"] + 1e-12)
    )
    gluten /= 1 + 5 * p["other_protein"]
    if options.measured:
        # Effective network strength, not extra gluten mass. Lower development
        # rate and greater potential stiffness are separate characteristics.
        gluten *= p["network_strength"]
    if not options.gluten:
        gluten = 0.0
    # Initial entrained air: intentionally conservative class/assay prior.
    phi = (
        min(0.45, 0.03 + 0.10 * p["foam"] * (1 - exp(-process.mixing_s / 60.0)))
        if (options.gas and process.mechanical_leavening)
        else 0.0
    )
    condensed_per_g = w + (1 - w) / 1.45
    density = (1 - phi) / condensed_per_g
    mass = process.mass_g if process.mass_g is not None else process.pour_ml * density
    assert mass is not None
    initial_ml = mass / density
    R0 = (initial_ml / (pi * 1.5)) ** 0.5 / 100  # initial 1.5 cm puddle depth
    R8 = R0**8
    # Ideal gas in mol. Keep separate ledgers for seed air and generated CO2.
    Rgas = 8.314462618
    pressure = 101325.0
    seed = (
        (initial_ml - mass * condensed_per_g)
        * 1e-6
        * pressure
        / (Rgas * (273.15 + process.initial_C))
    )
    max_co2 = (
        mass * p["baking_powder"] * process.co2_yield_g_per_g / 44.01
        if options.gas
        else 0.0
    )
    air = seed
    co2 = generated = lost = 0.0
    a = b = 0.0
    cold = rheology(p, w, a, b, gluten, process.initial_C, options=options)
    trace = []
    num = int(np.ceil(process.duration_s / step_s))
    dt = process.duration_s / num
    heat = None
    if thermal is not None:
        from .thermal_v4 import HeatState

        heat = HeatState.from_recipe(grams, catalog, mass, process.initial_C)
    for i in range(num + 1):
        time = i * dt
        temp = process.initial_C + (process.wet_peak_C - process.initial_C) * (
            1 - exp(-time / process.heating_tau_s)
        )
        if heat is not None:
            temp = heat.temperature_C
        water = max(0.0, w - lost)
        r = rheology(p, water, a, b, gluten, temp, options=options)
        set_fraction = min(
            1.0,
            (p["starch"] * a + p["heat_strength"] * b + gluten)
            / max(p["starch"] + p["heat_strength"] + p["gluten"], 1e-12),
        )
        condensed = max(0.0, mass * (water + (1 - w) / 1.45) - generated * 44.01 / 1.45)
        gas_ml = (air + co2) * Rgas * (temp + 273.15) / pressure * 1e6
        volume = condensed + gas_ml
        area = process.pan_area_cm2 or pi * (R8**0.125 * 100) ** 2
        height = 10 * volume / area
        trace.append(
            {
                "seconds": time,
                "temp_C": temp,
                "water_loss_g": mass * lost,
                "total_loss_g": mass * lost + (generated - co2) * 44.01,
                "co2_generated_mol": generated,
                "co2_retained_mol": co2,
                "co2_escaped_mol": generated - co2,
                "air_retained_mol": air,
                "air_escaped_mol": seed - air,
                "starch_set": a,
                "protein_set": b,
                "volume_ml": volume,
                "diameter_cm": 2 * (area / pi) ** 0.5,
                "height_mm": height,
                "eta_proxy_Pa_s": r["eta"],
                "G_storage_proxy_Pa": r["G_storage"],
            }
        )
        if heat is not None:
            trace[-1]["heat_balance_J"] = heat.residual_J
        if i == num:
            break
        hyd = (water - r["bound"]) / max(water, 1e-12)
        peak = 65.0 if options.generic_v2 else p["gel_peak"]
        a += (
            (1 - a) * (-np.expm1(-dt * _sigmoid((temp - peak) / 5) * hyd / 15))
            if p["starch"] > 0
            else 0.0
        )
        # Independent heat-set protein fraction; MGC controls gel contribution.
        gel_rate = min(1.0, p["gel_power"])
        b += (
            (1 - b) * (-np.expm1(-dt * _sigmoid((temp - 78) / 7) * gel_rate / 20))
            if p["protein"] > 0
            else 0.0
        )
        release = (max_co2 - generated) * (
            -np.expm1(-dt * _sigmoid((temp - 55) / 8) / 35)
        )
        generated += release
        co2 += release
        vent = (
            (0.002 + 0.035 * (1 - set_fraction) / (1 + r["eta"]))
            * (1.2 - 0.7 * p["foam_stability"])
            if options.gas
            else 0.0
        )
        survive = exp(-max(0.0, vent) * dt)
        air *= survive
        co2 *= survive
        if process.pan_area_cm2 is None:
            # Axisymmetric gravity-driven spreading scaling, arrested by setting.
            mobility = (1 - set_fraction) ** 3 / max(r["eta"], 0.02)
            R8 += dt * 0.025 * 1000 * 9.81 * (volume * 1e-6) ** 3 * mobility
        evaporation = (
            0.0002 * area * _sigmoid((temp - 70) / 9) * hyd * (water / w) * dt / mass
        )
        if heat is None:
            lost += min(water, max(0.0, evaporation))
        else:
            heat.advance(
                thermal, area_cm2=area, height_mm=height, free_water_fraction=hyd, dt=dt
            )
            lost = heat.lost_kg * 1000 / mass
    final = trace[-1]
    r = rheology(p, w - lost, a, b, gluten, final["temp_C"], options=options)
    pore = max(
        0.0,
        (final["volume_ml"] - condensed) / max(final["volume_ml"], 1e-12),
    )
    # A porous material's apparent stiffness falls with void fraction.
    hardness = max(0.001, r["G_storage"] * (1 - pore) ** 2)
    if options.measured:
        # Relative cooling/setback proxy: measured amylose and final RVA
        # viscosity scale the starch component, not the protein network.
        starch_share = p["starch"] / max(
            1e-12, p["starch"] + p["heat_strength"] + gluten
        )
        hardness *= (1 - starch_share) + starch_share * p["amylose_ratio"] * p[
            "rva_final_ratio"
        ]
    return {
        "profile": p,
        "initial_density_g_ml": density,
        "initial_ml": initial_ml,
        "mass_g": mass,
        "gluten_network": gluten,
        "cold_K_proxy": cold["K"],
        "cold_n_proxy": cold["n"],
        "cold_eta_proxy": cold["eta"],
        "cold_bound_fraction": cold["bound"],
        "hot_eta_proxy": r["eta"],
        "hot_modulus_proxy": r["G_storage"],
        "pore_fraction": pore,
        "hardness_proxy": hardness,
        "final_moisture_pct": 100 * mass * (w - lost) / (mass - final["total_loss_g"]),
        "loss_pct": 100 * final["total_loss_g"] / mass,
        "specific_volume_ml_g": final["volume_ml"] / (mass - final["total_loss_g"]),
        "absorption_proxy": 100 * p["uptake"] / max(1 - w, 1e-12),
        "final": final,
        "trace": trace,
        "seed_air_mol": seed,
        "max_co2_mol": max_co2,
        "warnings": [
            (
                (
                    "Prescribed temperature, "
                    if heat is None
                    else "Lumped wet-core temperature, "
                )
                + "approximate kinetics, geometry and rheology; "
                "not validated quantitative texture or food-safety predictions."
            ),
            "WHC is protocol-dependent; missing measurements use explicit class priors.",
        ]
        + p["warnings"],
    } | (
        {
            "thermal": heat.summary(),
            "thermal_warning": (
                "Lumped wet-core energy balance; contact and mass transfer are assumed, not measured."
            ),
        }
        if heat is not None
        else {}
    )


def rheology_curve(
    grams,
    process=DEFAULT,
    *,
    shear_rates=(10.0, 50.0, 200.0),
    frequency_rad_s=1.0,
    temperatures=(25.0, 50.0, 75.0, 90.0),
):
    """Sample the evolving model at requested temperatures and shear rates.

    Uses the first heating traversal; requested temperatures outside the
    simulated range are rejected. These are not measured constitutive curves.
    """
    s = simulate(grams, process)
    p = s["profile"]
    trace = s["trace"]
    ts = [r["temp_C"] for r in trace]
    rows = []
    for temp in temperatures:
        if not isfinite(temp) or not ts[0] <= temp <= ts[-1]:
            raise ValueError("Requested temperature outside simulated range")
        state = {
            k: float(np.interp(temp, ts, [r[k] for r in trace]))
            for k in ("water_loss_g", "starch_set", "protein_set")
        }
        for rate in shear_rates:
            r = rheology(
                p,
                p["water"] - state["water_loss_g"] / s["mass_g"],
                state["starch_set"],
                state["protein_set"],
                s["gluten_network"],
                temp,
                shear_s=rate,
                omega=frequency_rad_s,
            )
            rows.append(
                {
                    "temperature_C": temp,
                    "shear_rate_s_inv": rate,
                    "frequency_rad_s": frequency_rad_s,
                    "eta_proxy_Pa_s": r["eta"],
                    "G_storage_proxy_Pa": r["G_storage"],
                    "G_loss_proxy_Pa": r["G_loss"],
                }
            )
    return rows
