"""Experimental multiphase v7 solver; previous physics are preserved."""

from copy import deepcopy
from dataclasses import asdict, dataclass
from math import exp, pi, sqrt

import numpy as np

from .closures_v6 import EMPTY_ASSAYS, VentedBubbles, aeration, measured_hb
from .gel_v7 import protein_population, starch_population, starch_step
from .materials_v4 import CATALOG_V4
from .mechanics import DEFAULT, _sigmoid, hydration, profile, rheology
from .multiphase_v7 import MW_WATER, MultiphaseBubbles
from .physics_v5 import (
    DEFAULT_BOUNDARY,
    MEASURED,
    P_ATM,
    RGAS,
    kinetics,
    protein_step,
    spread,
)
from .spatial_v6 import CP_REF, OvenSlab
from .thermal_v4 import LATENT


@dataclass(frozen=True)
class ModulesV7:
    multiphase: bool = True
    gelation: bool = True
    microstructure: bool = True
    adaptive: bool = True


ALL_V7 = ModulesV7()


@dataclass
class State:
    heat: OvenSlab
    bubble: object
    starch: np.ndarray
    proteins: np.ndarray
    radius: float
    a: float = 0.0
    b: float = 0.0
    swollen: float = 0.0
    generated: float = 0.0
    gel_J: float = 0.0
    surface_water_loss_kg: float = 0.0


def simulate_v7(
    grams,
    process=DEFAULT,
    *,
    boundary=DEFAULT_BOUNDARY,
    modules=ALL_V7,
    assays=EMPTY_ASSAYS,
    starch_assays=None,
    cold_reaction_fraction=0.25,
    catalog=CATALOG_V4,
    step_s=2.0,
    cells=7,
    flip_s=None,
    whip_s=0.0,
    tolerance=0.025,
    min_step_s=0.125,
):
    """Step-doubling local error control, exact flip and end events.

    step_s is maximum when adaptive; otherwise fixed maximum. All outputs
    are reduced-order proxies. Gel latent and vapor flux are internal energy
    transfers accounted within the slab ledger (not discarded as heat loss).
    """
    if not (
        0.05 <= min_step_s <= step_s <= 5
        and 0 < tolerance <= 0.2
        and 0 <= cold_reaction_fraction <= 1
        and whip_s >= 0
    ):
        raise ValueError("Invalid v7 numerical or process inputs")
    p = profile(grams, MEASURED, catalog)
    w, solid = p["water"], 1 - p["water"]
    available = w - hydration(w, 0.35 * p["uptake"])
    gluten = (
        p["gluten"]
        * (1 - exp(-process.mixing_s / p["network_tau_s"]))
        * available
        / (available + 0.5 * p["gluten"] + 1e-12)
    )
    gluten *= p["network_strength"] / (1 + 5 * p["other_protein"])
    density, condensed_per_g, warning = aeration(
        grams, catalog, process, p, whip_s, assays
    )
    dry_specific = (condensed_per_g - w) / solid
    if dry_specific <= 0:
        raise ValueError("Incompatible initial density and moisture")
    mass = process.mass_g if process.mass_g is not None else process.pour_ml * density
    initial_ml = mass / density
    radius = sqrt(initial_ml / (pi * 1.5)) / 100
    seed = max(
        0,
        (initial_ml - mass * condensed_per_g)
        * 1e-6
        * P_ATM
        / (RGAS * (273.15 + process.initial_C)),
    )
    max_co2 = mass * p["baking_powder"] * process.co2_yield_g_per_g / 44.01
    pre = max_co2 * cold_reaction_fraction * (1 - exp(-process.mixing_s / 60))
    max_hot = max_co2 - pre
    pop = (
        protein_population(grams, catalog)
        if modules.gelation
        else kinetics(grams, catalog)
    )
    starch_pop = starch_population(
        grams, catalog, starch_assays or {}, modules.gelation, modules.microstructure
    )
    # Actual mixed sugar fraction includes named sugars only, not estimated starch.
    sugar_ratio = grams.get("sugar", 0) / max(sum(grams.values()) * w, 1e-12)
    s = State(
        OvenSlab.create(grams, catalog, mass, process.initial_C, cells),
        (MultiphaseBubbles if modules.multiphase else VentedBubbles).seed(
            seed, process.initial_C
        ),
        np.zeros((len(starch_pop), cells)),
        np.zeros((len(pop), cells)),
        radius,
    )
    cold = rheology(p, w, 0, 0, gluten, process.initial_C, options=MEASURED)
    cold_k, cold_n, cold_y, _ = measured_hb(cold, cold, process.initial_C, 0, assays)

    def values(st):
        h = st.heat
        bub = st.bubble
        temp = float(h.temperature.mean())
        water = max(0, w - h.lost_kg * 1000 / mass)
        # Swelling affects effective rheology independently of fractional transition.
        effective_starch = min(1.0, st.swollen if modules.microstructure else st.a)
        r = rheology(
            p,
            water,
            effective_starch,
            st.b,
            gluten,
            float(np.clip(temp, 0, 150)),
            options=MEASURED,
        )
        # Local network formation, not cold gluten, supports hot pore walls.
        denom = max(p["starch"] + p["heat_strength"], 1e-12)
        hot = min(
            1, (p["starch"] * effective_starch + p["heat_strength"] * st.b) / denom
        )
        setting = min(
            1,
            (p["starch"] * effective_starch + p["heat_strength"] * st.b + gluten)
            / max(denom + p["gluten"], 1e-12),
        )
        k, n, y, gp = measured_hb(r, cold, temp, setting, assays)
        eta = (y + k * 50**n) / 50
        vapor = float(bub.vapor.sum()) if modules.multiphase else 0.0
        dissolved = bub.dissolved if modules.multiphase else 0.0
        co2 = float(bub.co2.sum())
        escaped = st.generated - dissolved - co2
        condensed = max(
            1e-6,
            mass * (water + solid * dry_specific)
            - (st.generated - dissolved) * 44.01 * dry_specific,
        )
        gas = bub.volume(temp)
        volume = condensed + gas
        area = process.pan_area_cm2 or pi * (st.radius * 100) ** 2
        height = 10 * volume / area
        water_loss = 1000 * (
            st.surface_water_loss_kg + getattr(bub, "escaped_vapor", 0.0) * MW_WATER
        )
        loss = water_loss + escaped * 44.01
        return (
            temp,
            water,
            r,
            hot,
            k,
            n,
            y,
            gp,
            eta,
            condensed,
            gas,
            volume,
            area,
            height,
            water_loss,
            loss,
            co2,
            dissolved,
            vapor,
        )

    def advance(st, t, dt):
        (
            temp,
            water,
            r,
            hot,
            k,
            n,
            y,
            gp,
            eta,
            condensed,
            gas,
            volume,
            area,
            height,
            *_,
        ) = values(st)
        h = st.heat
        hyd = max(0, water - r["bound"]) / max(water, 1e-12)
        if (modules.gelation or modules.microstructure) and len(starch_pop):
            st.starch, st.a, st.swollen, q = starch_step(
                st.starch,
                starch_pop,
                h.temperature,
                hyd,
                dt,
                sugar_ratio if modules.gelation else 0.0,
                h,
                mass,
            )
            st.gel_J += q
        else:
            # Old v6 single merged transition (reuse ndarray for local states).
            if len(starch_pop):
                st.starch += (1 - st.starch) * -np.expm1(
                    -dt
                    / (
                        1
                        + np.exp(np.clip((p["gel_peak"] - h.temperature) / 5, -60, 60))
                    )
                    * hyd
                    / 15
                )
                st.a = st.swollen = float(st.starch.mean())
        local_w = h.masses[:, 0] * 1000 / mass * cells
        st.proteins, strength = protein_step(
            st.proteins, pop, h.temperature, local_w, dt
        )
        st.b = min(1, strength / max(p["heat_strength"], 1e-12))
        release = (max_hot - st.generated) * -np.expm1(
            -dt * _sigmoid((temp - 55) / 8) / 35
        )
        st.generated += release
        if modules.multiphase:
            # Activity proxy (same class as v6); sugar is an explicit osmolyte modifier.
            activity = float(
                np.clip(
                    water / max(water + 0.15 * solid + 0.1 * sugar_ratio * w, 1e-20),
                    0,
                    1,
                )
            )
            st.bubble.advance(
                release,
                temp,
                eta,
                y,
                height / 1000,
                hot,
                p["foam_stability"],
                dt,
                condensed,
                gp,
                h,
                max(0, mass * water / 1000),
                activity,
            )
        else:
            st.bubble.advance(
                release,
                temp,
                eta,
                y,
                height / 1000,
                hot,
                p["foam_stability"],
                dt,
                condensed,
                gp,
            )
        if process.pan_area_cm2 is None:
            st.radius = spread(st.radius, volume, k, n, y, density, dt)
        water_before = h.lost_kg
        h.advance(
            boundary,
            area,
            height,
            hyd,
            dt,
            flip_s is not None and t >= flip_s,
            porosity=gas / max(volume, 1e-12),
        )
        st.surface_water_loss_kg += h.lost_kg - water_before

    def error(a, b):
        av = values(a)
        bv = values(b)
        # Compare irreversible trajectory, geometry and phase inventories.
        errs = [
            float(np.max(np.abs(a.heat.temperature - b.heat.temperature))) / 0.5,
            abs(av[11] - bv[11]) / max(0.05, tolerance * bv[11]),
            abs(a.radius - b.radius) / max(1e-5, tolerance * b.radius),
            abs(av[1] - bv[1]) / max(1e-5, tolerance * w),
            abs(a.a - b.a) / tolerance,
            abs(a.b - b.b) / tolerance,
            abs(av[17] - bv[17]) / max(1e-8, tolerance * max_hot),
            abs(av[18] - bv[18]) / max(1e-8, tolerance * (seed + max_hot)),
        ]
        return max(errs)

    def snapshot(st, t):
        (
            temp,
            _water,
            _r,
            _hot,
            _k,
            _n,
            _y,
            gp,
            eta,
            _condensed,
            gas,
            volume,
            area,
            height,
            water_loss,
            loss,
            co2,
            dissolved,
            vapor,
        ) = values(st)
        air = float(st.bubble.air.sum())
        return {
            "seconds": t,
            "temp_C": temp,
            "min_temp_C": float(st.heat.temperature.min()),
            "max_temp_C": float(st.heat.temperature.max()),
            "water_loss_g": water_loss,
            "total_loss_g": loss,
            "co2_generated_mol": st.generated,
            "co2_retained_mol": co2 + dissolved,
            "co2_gas_mol": co2,
            "co2_dissolved_mol": dissolved,
            "co2_escaped_mol": st.generated - co2 - dissolved,
            "air_retained_mol": air,
            "air_escaped_mol": seed - air,
            "steam_mol": vapor,
            "steam_escaped_mol": getattr(st.bubble, "escaped_vapor", 0.0),
            "starch_set": st.a,
            "protein_set": st.b,
            "open_pore_ml": st.bubble.open_ml,
            "closed_gas_ml": gas - st.bubble.open_ml,
            "volume_ml": volume,
            "diameter_cm": 2 * sqrt(area / pi),
            "height_mm": height,
            "eta_proxy_Pa_s": eta,
            "G_storage_proxy_Pa": gp,
            "heat_balance_J": st.heat.residual_J,
        }

    t = 0.0
    dt = step_s
    trace = [snapshot(s, t)]
    accepted = rejected = floor_hits = 0
    min_used = step_s
    while t < process.duration_s - 1e-9:
        remaining = process.duration_s - t
        if flip_s is not None and t < flip_s < t + remaining:
            remaining = flip_s - t
        dt = min(dt, remaining)
        if modules.adaptive:
            full = deepcopy(s)
            half = deepcopy(s)
            advance(full, t, dt)
            advance(half, t, dt / 2)
            advance(half, t + dt / 2, dt / 2)
            err = error(full, half)
            if err > 1 and dt > min_step_s + 1e-9:
                rejected += 1
                dt = max(min_step_s, dt * max(0.2, 0.8 / sqrt(err)))
                continue
            if err > 1:
                floor_hits += 1
            s = half
            next_dt = min(step_s, dt * min(2.0, max(0.5, 0.85 / sqrt(max(err, 1e-8)))))
        else:
            advance(s, t, dt)
            next_dt = step_s
        accepted += 1
        min_used = min(min_used, dt)
        t += dt
        trace.append(snapshot(s, t))
        dt = next_dt
    f = trace[-1]
    (
        _temp,
        water,
        _r,
        _hot,
        _k,
        _n,
        _y,
        gp,
        eta,
        _condensed,
        gas,
        volume,
        _area,
        _height,
        water_loss,
        loss,
        co2,
        dissolved,
        vapor,
    ) = values(s)
    pore = gas / max(volume, 1e-12)
    if (
        not np.isfinite([volume, loss, water_loss, co2, dissolved, vapor]).all()
        or mass - loss <= 0
    ):
        raise ArithmeticError("Invalid v7 final state")
    # Independent ledgers: closed gas, dissolved, escaped; vapor is a water store.
    co2_residual = (
        s.generated
        - co2
        - dissolved
        - getattr(s.bubble, "escaped_co2", s.generated - co2)
    )
    air_residual = (
        seed
        - float(s.bubble.air.sum())
        - getattr(s.bubble, "escaped_air", seed - float(s.bubble.air.sum()))
    )
    return {
        "profile": p,
        "initial_density_g_ml": density,
        "initial_ml": initial_ml,
        "mass_g": mass,
        "gluten_network": gluten,
        "cold_K_proxy": cold_k,
        "cold_n_proxy": cold_n,
        "cold_yield_Pa": cold_y,
        "cold_eta_proxy": cold_k * 50 ** (cold_n - 1) + cold_y / 50,
        "cold_bound_fraction": cold["bound"],
        "hot_eta_proxy": eta,
        "hot_modulus_proxy": gp,
        "pore_fraction": pore,
        "hardness_proxy": max(0.001, gp * (1 - pore) ** 2),
        "final_moisture_pct": 100
        * (mass * water + vapor * MW_WATER * 1000)
        / (mass - loss),
        "loss_pct": 100 * loss / mass,
        "specific_volume_ml_g": volume / (mass - loss),
        "absorption_proxy": 100 * p["uptake"] / solid,
        "final": f,
        "trace": trace,
        "seed_air_mol": seed,
        "max_co2_mol": max_hot,
        "total_potential_co2_mol": max_co2,
        "prepour_released_co2_mol": pre,
        "open_pore_ml": s.bubble.open_ml,
        "ruptured_mol": s.bubble.ruptured_mol,
        "assays": asdict(assays),
        "gas_balance": {
            "co2_residual_mol": co2_residual,
            "air_residual_mol": air_residual,
            "liquid_water_g": mass * water,
            "retained_steam_g": vapor * MW_WATER * 1000,
            "external_water_loss_g": water_loss,
            "surface_and_boiling_loss_g": 1000 * s.surface_water_loss_kg,
            "escaped_bubble_steam_g": getattr(s.bubble, "escaped_vapor", 0)
            * MW_WATER
            * 1000,
            "water_residual_g": mass * w
            - mass * water
            - vapor * MW_WATER * 1000
            - water_loss,
        },
        "thermal": {
            "residual_J": s.heat.residual_J,
            "heat_input_J": s.heat.input_J,
            "water_loss_g": water_loss,
            "gel_latent_J": s.gel_J,
            "evaporated_or_held_g": s.heat.lost_kg * 1000,
            "bubble_vapor_enthalpy_J": vapor
            * MW_WATER
            * (LATENT + CP_REF[0] * (100 - process.initial_C)),
            "external_exhaust_J": s.heat.exhaust_J
            - s.gel_J
            - vapor * MW_WATER * (LATENT + CP_REF[0] * (100 - process.initial_C)),
            "radiation_J": s.heat.radiation_J,
            "side_heat_J": s.heat.side_heat_J,
            "crust_mm": s.heat.crust_mm,
        },
        "numerics": {
            "accepted": accepted,
            "rejected": rejected,
            "floor_hits": floor_hits,
            "min_step_s": min_used,
            "adaptive": modules.adaptive,
            "tolerance": tolerance,
        },
        "warnings": p["warnings"]
        + ([warning] if warning else [])
        + (
            ["Adaptive local error tolerance exceeded at minimum step"]
            if floor_hits
            else []
        )
        + [
            "Experimental multiphase transport; pH, high-temperature solubility, gel kinetics and bubble pressure are approximations."
        ],
    }
