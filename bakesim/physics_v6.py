"""v0.6 experimental conservative pore-opening and oven transport."""

from dataclasses import asdict, dataclass
from math import exp, pi, sqrt

import numpy as np

from .closures_v6 import EMPTY_ASSAYS, VentedBubbles, aeration, measured_hb
from .materials_v4 import CATALOG_V4
from .mechanics import DEFAULT, _sigmoid, hydration, profile, rheology
from .physics_v5 import (
    DEFAULT_BOUNDARY,
    MEASURED,
    P_ATM,
    RGAS,
    Bubbles,
    kinetics,
    protein_step,
    spread,
)
from .spatial_v5 import Slab
from .spatial_v6 import OvenSlab


@dataclass(frozen=True)
class ModulesV6:
    venting: bool = True
    thermal: bool = True


ALL_V6 = ModulesV6()


def simulate_v6(
    grams,
    process=DEFAULT,
    *,
    boundary=DEFAULT_BOUNDARY,
    modules=ALL_V6,
    assays=EMPTY_ASSAYS,
    cold_reaction_fraction=0.25,
    catalog=CATALOG_V4,
    step_s=1.0,
    cells=7,
    flip_s=None,
    whip_s=0.0,
):
    if not 0.1 <= step_s <= 5 or whip_s < 0 or not 0 <= cold_reaction_fraction <= 1:
        raise ValueError("Invalid time step or whipping time")
    p = profile(grams, MEASURED, catalog)
    w, solid = p["water"], 1 - p["water"]
    water = w
    available = w - hydration(w, 0.35 * p["uptake"])
    gluten = (
        p["gluten"]
        * (1 - exp(-process.mixing_s / p["network_tau_s"]))
        * available
        / (available + 0.5 * p["gluten"] + 1e-12)
    )
    gluten *= p["network_strength"] / (1 + 5 * p["other_protein"])
    density, condensed_per_g, aeration_warning = aeration(
        grams, catalog, process, p, whip_s, assays
    )
    dry_specific = (condensed_per_g - w) / solid
    if dry_specific <= 0:
        raise ValueError("Incompatible measured density and recipe moisture")
    mass = process.mass_g if process.mass_g is not None else process.pour_ml * density
    initial_ml = mass / density
    radius = sqrt(initial_ml / (pi * 1.5)) / 100
    seed = (
        (initial_ml - mass * condensed_per_g)
        * 1e-6
        * P_ATM
        / (RGAS * (273.15 + process.initial_C))
    )
    seed = max(0.0, seed)
    max_co2 = mass * p["baking_powder"] * process.co2_yield_g_per_g / 44.01
    bubble = (
        VentedBubbles.seed(max(seed, 0.0), process.initial_C)
        if modules.venting
        else Bubbles.seed(max(seed, 0.0), process.initial_C)
    )
    # Acid/bicarbonate mixing release before pour. Seed gas volume (especially
    # if measured) already includes any gas that survives mixing; do not add it again.
    pre_released = (
        max_co2 * cold_reaction_fraction * (1 - exp(-process.mixing_s / 60))
        if modules.venting
        else 0.0
    )
    max_hot_co2 = max_co2 - pre_released
    air, co2, generated = seed, 0.0, 0.0
    heat = (OvenSlab if modules.thermal else Slab).create(
        grams, catalog, mass, process.initial_C, cells
    )
    pop = kinetics(grams, catalog)
    alpha = np.zeros(cells)
    denaturation = np.zeros((len(pop), len(alpha)))
    b = 0.0
    cold = rheology(p, w, 0.0, 0.0, gluten, process.initial_C, options=MEASURED)
    cold_k, cold_n, cold_yield, _ = measured_hb(
        cold, cold, process.initial_C, 0.0, assays
    )
    trace = []
    count = int(np.ceil(process.duration_s / step_s))
    dt = process.duration_s / count
    for i in range(count + 1):
        temps = heat.temperature
        temp = float(temps.mean())
        a = float(alpha.mean())
        r = rheology(
            p, water, a, b, gluten, float(np.clip(temp, 0, 150)), options=MEASURED
        )
        sf = min(
            1.0,
            (p["starch"] * a + p["heat_strength"] * b + gluten)
            / max(p["starch"] + p["heat_strength"] + p["gluten"], 1e-12),
        )
        # Setting for bubble-wall support excludes cold gluten contribution.
        hot_setting = min(
            1.0,
            (p["starch"] * a + p["heat_strength"] * b)
            / max(p["starch"] + p["heat_strength"], 1e-12),
        )
        k, n, yield_pa, gp = measured_hb(r, cold, temp, sf, assays)
        eta = (yield_pa + k * 50**n) / 50
        condensed = max(
            1e-6,
            mass * (water + solid * dry_specific) - generated * 44.01 * dry_specific,
        )
        gas_ml = bubble.volume(temp)
        air, co2 = float(bubble.air.sum()), float(bubble.co2.sum())
        volume = condensed + gas_ml
        area = process.pan_area_cm2 or pi * (radius * 100) ** 2
        height = 10 * volume / area
        loss = mass * (w - water) + (generated - co2) * 44.01
        trace.append(
            {
                "seconds": i * dt,
                "temp_C": temp,
                "min_temp_C": float(temps.min()),
                "max_temp_C": float(temps.max()),
                "water_loss_g": mass * (w - water),
                "total_loss_g": loss,
                "co2_generated_mol": generated,
                "co2_retained_mol": co2,
                "co2_escaped_mol": generated - co2,
                "air_retained_mol": air,
                "air_escaped_mol": seed - air,
                "starch_set": a,
                "protein_set": b,
                "open_pore_ml": bubble.open_ml if modules.venting else 0.0,
                "closed_gas_ml": gas_ml - (bubble.open_ml if modules.venting else 0.0),
                "volume_ml": volume,
                "diameter_cm": 2 * sqrt(area / pi),
                "height_mm": height,
                "eta_proxy_Pa_s": eta,
                "G_storage_proxy_Pa": gp,
                "heat_balance_J": heat.residual_J,
            }
        )
        if i == count:
            break
        hyd = max(0.0, water - r["bound"]) / max(water, 1e-12)
        alpha += (1 - alpha) * (
            -np.expm1(
                -dt
                / (1 + np.exp(np.clip((p["gel_peak"] - temps) / 5, -60, 60)))
                * hyd
                / 15
            )
        )
        local_w = heat.masses[:, 0] * 1000 / mass * len(alpha)
        denaturation, strength = protein_step(denaturation, pop, temps, local_w, dt)
        b = min(1.0, strength / max(p["heat_strength"], 1e-12))
        release = (max_hot_co2 - generated) * (
            -np.expm1(-dt * _sigmoid((temp - 55) / 8) / 35)
        )
        generated += release
        if modules.venting:
            bubble.advance(
                release,
                temp,
                eta,
                yield_pa,
                height / 1000,
                hot_setting,
                p["foam_stability"],
                dt,
                condensed,
                gp,
            )
        else:
            bubble.advance(
                release, temp, eta, yield_pa, height / 1000, sf, p["foam_stability"], dt
            )
        if process.pan_area_cm2 is None:
            radius = spread(radius, volume, k, n, yield_pa, density, dt)
        flip = flip_s is not None and i * dt >= flip_s
        if modules.thermal:
            heat.advance(
                boundary,
                area,
                height,
                hyd,
                dt,
                flip,
                porosity=gas_ml / max(volume, 1e-12),
            )
        else:
            heat.advance(boundary, area, height, hyd, dt, flip)
        water = max(0.0, w - heat.lost_kg * 1000 / mass)
    f = trace[-1]
    pore = gas_ml / max(volume, 1e-12)
    hardness = max(0.001, gp * (1 - pore) ** 2)
    starch_share = p["starch"] / max(1e-12, p["starch"] + p["heat_strength"] + gluten)
    hardness *= (
        1 - starch_share + starch_share * p["amylose_ratio"] * p["rva_final_ratio"]
    )
    return {
        "profile": p,
        "initial_density_g_ml": density,
        "initial_ml": initial_ml,
        "mass_g": mass,
        "gluten_network": gluten,
        "cold_K_proxy": cold_k,
        "cold_n_proxy": cold_n,
        "cold_yield_Pa": cold_yield,
        "cold_eta_proxy": cold_k * 50 ** (cold_n - 1) + cold_yield / 50,
        "cold_bound_fraction": cold["bound"],
        "hot_eta_proxy": eta,
        "hot_modulus_proxy": gp,
        "pore_fraction": pore,
        "hardness_proxy": hardness,
        "final_moisture_pct": 100 * mass * water / (mass - loss),
        "loss_pct": 100 * loss / mass,
        "specific_volume_ml_g": volume / (mass - loss),
        "absorption_proxy": 100 * p["uptake"] / solid,
        "final": f,
        "trace": trace,
        "seed_air_mol": seed,
        "max_co2_mol": max_hot_co2,
        "total_potential_co2_mol": max_co2,
        "prepour_released_co2_mol": pre_released,
        "assays": asdict(assays),
        "open_pore_ml": bubble.open_ml if modules.venting else 0.0,
        "ruptured_mol": bubble.ruptured_mol if modules.venting else 0.0,
        "thermal": {
            "residual_J": heat.residual_J,
            "heat_input_J": heat.input_J,
            "water_loss_g": heat.lost_kg * 1000,
            "radiation_J": getattr(heat, "radiation_J", 0.0),
            "side_heat_J": getattr(heat, "side_heat_J", 0.0),
            "crust_mm": getattr(heat, "crust_mm", 0.0),
        },
        "warnings": p["warnings"]
        + ([aeration_warning] if aeration_warning else [])
        + [
            "Experimental v6 vented pore network, oven transport and optional batter assays; coefficients remain priors; not validated food safety or texture."
        ],
    }
