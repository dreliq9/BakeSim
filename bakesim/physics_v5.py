"""Experimental coupled mechanics, with four independently removable modules."""

from dataclasses import dataclass, replace
from math import exp, pi, sqrt

import numpy as np

from .materials_v4 import CATALOG_V4
from .mechanics import DEFAULT, FULL, _sigmoid, hydration, profile, rheology
from .spatial_v5 import Slab
from .thermal_v4 import Boundary, HeatState

MEASURED = replace(FULL, measured=True)
# Frozen geometric K ratio and mean n residual from ten OLD BS25 batters.
K_SCALE = 0.49840513591594626
N_SHIFT = 0.0051338991514546465
RGAS = 8.314462618
P_ATM = 101325.0
SIGMA = 0.05  # N/m, interface-tension prior, not a lot assay

# (protein fraction, transition midpoint C, time constant s, gel efficacy).
# Midpoints anchored to literature where available; rates/efficacy are priors.
PROTEINS = {
    "egg": ((0.35, 65.0, 25.0, 0.8), (0.65, 84.0, 35.0, 1.0)),
    "whey": ((1.0, 76.0, 35.0, 0.85),),
    "soy": ((0.55, 73.0, 45.0, 0.45), (0.45, 90.0, 60.0, 0.45)),
    "pea": ((1.0, 86.0, 55.0, 0.4),),
    "casein": ((1.0, 95.0, 80.0, 0.0),),  # no simple thermal denaturation gel
    "wheat": ((1.0, 75.0, 50.0, 0.25),),
    "cricket": ((1.0, 80.0, 55.0, 0.3),),  # unknown prior, not measured
    "plant": ((1.0, 85.0, 55.0, 0.35),),
    "flour": ((1.0, 80.0, 50.0, 0.25),),
    "milk": ((0.2, 76.0, 35.0, 0.85), (0.8, 95.0, 80.0, 0.0)),
    "other": ((1.0, 80.0, 50.0, 0.1),),
}


@dataclass(frozen=True)
class Modules:
    rheology: bool = True
    bubbles: bool = True
    spatial: bool = True
    proteins: bool = True


ALL = Modules()
DEFAULT_BOUNDARY = Boundary()


def protein_kind(name, material):
    if "casein" in name or name == "mcc88":
        return "casein"
    for key in ("soy", "pea", "cricket"):
        if key in name:
            return key
    return material.kind if material.kind in PROTEINS else "other"


def kinetics(grams, catalog):
    total = sum(grams.values())
    populations = []
    for name, g in grams.items():
        m = catalog[name]
        if g * m.protein == 0:
            continue
        for frac, peak, tau, efficacy in PROTEINS[protein_kind(name, m)]:
            populations.append(
                (
                    g / total * m.protein * frac,
                    peak,
                    tau,
                    efficacy,
                    (m.mgc or 15.0) / 100,
                )
            )
    return np.array(populations, dtype=float).reshape(-1, 5)


def protein_step(state, pop, temps, water, dt):
    if not len(pop):
        return state, 0.0
    # Denaturation and gel formation distinct: network contribution is
    # concentration gated. MGC is a transferred proxy, not batter threshold.
    t = np.asarray(temps)[None, :]
    rates = (
        1 / (1 + np.exp(np.clip((pop[:, 1, None] - t) / 4, -60, 60))) / pop[:, 2, None]
    )
    state += (1 - state) * (-np.expm1(-dt * rates))
    concentration = pop[:, 0, None] / np.maximum(
        np.asarray(water)[None, :] + pop[:, 0, None], 1e-10
    )
    gate = np.minimum(1.0, concentration / pop[:, 4, None])
    contribution = np.mean(
        np.sum(state * pop[:, 0, None] * pop[:, 3, None] * gate, axis=0)
    )
    return state, float(contribution)


def hb(stress_r, shear, set_fraction=0.0):
    """Herschel–Bulkley stress; K/n calibrated against old batters only."""
    k = max(0.01, K_SCALE * stress_r["K"])
    n = float(np.clip(stress_r["n"] + N_SHIFT, 0.2, 1.0))
    yield_pa = 0.10 * k + 1200 * set_fraction**2
    return yield_pa + k * shear**n, k, n, yield_pa


def spread(R, volume_ml, k, n, yield_pa, density, dt):
    """Gravity-driven shallow-film spread, implicit radius update.

    Mean basal stress rho*g*h^2/R; shear-to-flow factor 1/3 is a
    thin-film approximation, not a measured moving-contact-line model.
    """
    v = volume_ml * 1e-6

    def speed(radius):
        h = v / (pi * radius**2)
        stress = density * 1000 * 9.81 * h * h / radius
        return h / 3 * (max(0.0, stress - yield_pa) / k) ** (1 / n)

    lo, hi = R, R + dt * speed(R)
    for _ in range(28):
        mid = (lo + hi) / 2
        if mid - R > dt * speed(mid):
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


@dataclass
class Bubbles:
    number: np.ndarray
    air: np.ndarray
    co2: np.ndarray

    @classmethod
    def seed(cls, air, temperature):
        radii = np.array([0.15, 0.4, 0.9]) * 1e-3
        shares = np.array([0.25, 0.50, 0.25])
        per = (
            4
            * pi
            / 3
            * radii**3
            * (P_ATM + 2 * SIGMA / radii)
            / (RGAS * (temperature + 273.15))
        )
        # At least tiny nucleation sites for mechanically unaerated batters.
        return cls(np.maximum(1.0, shares * air / per), shares * air, np.zeros(3))

    def radii(self, temperature):
        mol = (self.air + self.co2) / np.maximum(self.number, 1e-20)
        rhs = mol * RGAS * (temperature + 273.15) / (4 * pi / 3)
        r = np.cbrt(rhs / P_ATM)
        for _ in range(5):
            r -= (P_ATM * r**3 + 2 * SIGMA * r**2 - rhs) / np.maximum(
                3 * P_ATM * r * r + 4 * SIGMA * r, 1e-30
            )
        return np.maximum(r, 0.0)

    def volume(self, temperature):
        return float(
            np.sum(self.number * 4 * pi / 3 * self.radii(temperature) ** 3) * 1e6
        )

    def advance(
        self, release, temp, eta, yield_pa, depth_m, set_fraction, stability, dt
    ):
        # Equal partition of released CO2 by existing interfacial area.
        r = self.radii(temp)
        interface = self.number * r * r
        share = (
            interface / interface.sum()
            if interface.sum() > 0
            else np.array([0.25, 0.5, 0.25])
        )
        self.co2 += release * share
        r = self.radii(temp)
        # Buoyancy stress must exceed yield; Stokes rise is a dilute-bubble proxy.
        velocity = 2 * 1000 * 9.81 * r * r / (9 * max(0.02, eta))
        velocity *= np.maximum(0.0, 1 - yield_pa / np.maximum(1000 * 9.81 * r, 1e-20))
        # Population balance within each size class, gas mass conserved.
        # Fixed collision efficiency and differential rise are priors.
        total_v = max(self.volume(temp) * 1e-6, 1e-12)
        collision = 0.03 * (1 - 0.8 * stability) * pi * (2 * r) ** 2 * (0.2 * velocity)
        self.number /= 1 + dt * collision * self.number / total_v * (1 - set_fraction)
        hazard = velocity / max(depth_m, 1e-5) * (1 - set_fraction) + 0.0005 * (
            1 - set_fraction
        )
        survival = np.exp(-dt * hazard)
        self.number *= survival
        self.air *= survival
        self.co2 *= survival


def simulate_v5(
    grams,
    process=DEFAULT,
    *,
    boundary=DEFAULT_BOUNDARY,
    modules=ALL,
    catalog=CATALOG_V4,
    step_s=1.0,
    cells=7,
    flip_s=None,
    whip_s=0.0,
):
    if not 0.1 <= step_s <= 5 or whip_s < 0:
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
    phi = (
        min(0.45, 0.03 + 0.10 * p["foam"] * (1 - exp(-process.mixing_s / 60)))
        if process.mechanical_leavening
        else 0.0
    )
    if modules.bubbles and process.mechanical_leavening and whip_s:
        # Air incorporation from separately whipped liquid egg whites; prior.
        egg_share = sum(
            g * catalog[n].water for n, g in grams.items() if catalog[n].kind == "egg"
        ) / sum(grams.values())
        phi = min(0.60, phi + 0.65 * egg_share * (1 - exp(-whip_s / 120)))
    condensed_per_g = w + solid / 1.45
    density = (1 - phi) / condensed_per_g
    mass = process.mass_g if process.mass_g is not None else process.pour_ml * density
    initial_ml = mass / density
    radius = sqrt(initial_ml / (pi * 1.5)) / 100
    seed = (
        (initial_ml - mass * condensed_per_g)
        * 1e-6
        * P_ATM
        / (RGAS * (273.15 + process.initial_C))
    )
    max_co2 = mass * p["baking_powder"] * process.co2_yield_g_per_g / 44.01
    bubble = Bubbles.seed(seed, process.initial_C)
    air, co2, generated = seed, 0.0, 0.0
    heat = (
        Slab.create(grams, catalog, mass, process.initial_C, cells)
        if modules.spatial
        else HeatState.from_recipe(grams, catalog, mass, process.initial_C)
    )
    pop = kinetics(grams, catalog)
    alpha = np.zeros(cells if modules.spatial else 1)
    denaturation = np.zeros((len(pop), len(alpha)))
    b = 0.0
    cold = rheology(p, w, 0.0, 0.0, gluten, process.initial_C, options=MEASURED)
    _, cold_k, cold_n, cold_yield = hb(cold, 50.0)
    if not modules.rheology:
        cold_k, cold_n, cold_yield = cold["K"], cold["n"], 0.0
    trace = []
    count = int(np.ceil(process.duration_s / step_s))
    dt = process.duration_s / count
    for i in range(count + 1):
        temps = heat.temperature if modules.spatial else np.array([heat.temperature_C])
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
        tau, k, n, yield_pa = hb(r, 50.0, sf)
        eta = tau / 50 if modules.rheology else r["eta"]
        if not modules.rheology:
            yield_pa = 0.0
        condensed = max(0.0, mass * (water + solid / 1.45) - generated * 44.01 / 1.45)
        if modules.bubbles:
            gas_ml = bubble.volume(temp)
            air, co2 = float(bubble.air.sum()), float(bubble.co2.sum())
        else:
            gas_ml = (air + co2) * RGAS * (temp + 273.15) / P_ATM * 1e6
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
                "volume_ml": volume,
                "diameter_cm": 2 * sqrt(area / pi),
                "height_mm": height,
                "eta_proxy_Pa_s": eta,
                "G_storage_proxy_Pa": r["G_storage"],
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
        if modules.proteins:
            local_w = (
                heat.masses[:, 0] * 1000 / mass * len(alpha)
                if modules.spatial
                else np.array([water])
            )
            denaturation, strength = protein_step(denaturation, pop, temps, local_w, dt)
            b = min(1.0, strength / max(p["heat_strength"], 1e-12))
        else:
            b += (1 - b) * (
                -np.expm1(
                    -dt * _sigmoid((temp - 78) / 7) * min(1.0, p["gel_power"]) / 20
                )
            )
        release = (max_co2 - generated) * (
            -np.expm1(-dt * _sigmoid((temp - 55) / 8) / 35)
        )
        generated += release
        if modules.bubbles:
            bubble.advance(
                release, temp, eta, yield_pa, height / 1000, sf, p["foam_stability"], dt
            )
        else:
            co2 += release
            vent = (0.002 + 0.035 * (1 - sf) / (1 + eta)) * (
                1.2 - 0.7 * p["foam_stability"]
            )
            air *= exp(-vent * dt)
            co2 *= exp(-vent * dt)
        if process.pan_area_cm2 is None:
            if modules.rheology:
                radius = spread(radius, volume, k, n, yield_pa, density, dt)
            else:
                radius = (
                    radius**8
                    + dt
                    * 0.025
                    * 1000
                    * 9.81
                    * (volume * 1e-6) ** 3
                    * (1 - sf) ** 3
                    / max(eta, 0.02)
                ) ** 0.125
        if modules.spatial:
            heat.advance(
                boundary, area, height, hyd, dt, flip_s is not None and i * dt >= flip_s
            )
        else:
            heat.advance(
                boundary,
                area_cm2=area,
                height_mm=height,
                free_water_fraction=hyd,
                dt=dt,
            )
        water = max(0.0, w - heat.lost_kg * 1000 / mass)
    f = trace[-1]
    pore = gas_ml / max(volume, 1e-12)
    hardness = max(0.001, r["G_storage"] * (1 - pore) ** 2)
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
        "hot_modulus_proxy": r["G_storage"],
        "pore_fraction": pore,
        "hardness_proxy": hardness,
        "final_moisture_pct": 100 * mass * water / (mass - loss),
        "loss_pct": 100 * loss / mass,
        "specific_volume_ml_g": volume / (mass - loss),
        "absorption_proxy": 100 * p["uptake"] / solid,
        "final": f,
        "trace": trace,
        "seed_air_mol": seed,
        "max_co2_mol": max_co2,
        "thermal": {
            "residual_J": heat.residual_J,
            "heat_input_J": heat.input_J,
            "water_loss_g": heat.lost_kg * 1000,
        },
        "warnings": p["warnings"]
        + [
            "Experimental slab, bubble, HB and species kinetics; unmeasured transfer coefficients and geometry; not validated food safety or texture."
        ],
    }
