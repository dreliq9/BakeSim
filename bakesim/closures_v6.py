"""Experimental gas, rheometer and aeration closures in SI units."""

from dataclasses import dataclass
from math import exp, isfinite, pi

import numpy as np

from .physics_v5 import SIGMA, Bubbles, hb
from .thermal_v4 import RHO, HeatState


@dataclass(frozen=True)
class BatterAssays:
    """Optional independent measurements before baking, not fitted outcomes.

    Curve rows: (temperature C, K Pa s^n, n, yield Pa, G' Pa).
    A steady power law does not measure yield stress; leave yield absent.
    Curves are assay-protocol dependent, not universal material constants.
    """

    density_g_ml: float | None = None
    degassed_density_g_ml: float | None = None
    K_Pa_sn: float | None = None
    n: float | None = None
    yield_Pa: float | None = None
    Gp_Pa: float | None = None
    curve: tuple = ()

    def __post_init__(self):
        for v in (
            self.density_g_ml,
            self.degassed_density_g_ml,
            self.K_Pa_sn,
            self.Gp_Pa,
        ):
            if v is not None and (not isfinite(v) or v <= 0):
                raise ValueError("Positive finite assay required")
        if self.n is not None and not 0 < self.n <= 1:
            raise ValueError("Expected shear thinning exponent in (0,1]")
        if self.yield_Pa is not None and (
            not isfinite(self.yield_Pa) or self.yield_Pa < 0
        ):
            raise ValueError("Nonnegative finite yield stress required")
        if self.curve:
            a = np.asarray(self.curve, dtype=float)
            if (
                a.ndim != 2
                or a.shape[1] != 5
                or not np.isfinite(a).all()
                or not (
                    (np.diff(a[:, 0]) > 0).all()
                    and (a[:, 1] > 0).all()
                    and ((a[:, 2] > 0) & (a[:, 2] <= 1)).all()
                    and (a[:, 3:] >= 0).all()
                )
            ):
                raise ValueError(
                    "Curve requires increasing T, positive K, n in (0,1], nonnegative yield and G'"
                )
        if (
            self.density_g_ml is not None
            and self.degassed_density_g_ml is not None
            and self.density_g_ml > self.degassed_density_g_ml
        ):
            raise ValueError("Aerated density cannot exceed measured degassed density")


EMPTY_ASSAYS = BatterAssays()


def aeration(grams, catalog, process, p, whip_s, assays):
    """Constituent specific volumes; density discrepancies exposed, not hidden."""
    component = HeatState.from_recipe(grams, catalog, 1000.0, process.initial_C).masses
    # component masses are kg for a 1 kg recipe; m3/kg -> mL/g
    condensed = float(np.sum(component / RHO) * 1000)
    if assays.degassed_density_g_ml is not None:
        condensed = 1 / assays.degassed_density_g_ml
    # Whole egg fat can destabilize foam relative to separated egg white.
    foam = p["foam"] / (1 + 4 * p["fat"])
    phi = (
        min(0.45, 0.025 + 0.10 * foam * (1 - exp(-process.mixing_s / 60)))
        if process.mechanical_leavening
        else 0.0
    )
    if whip_s and process.mechanical_leavening:
        share = sum(
            g * catalog[n].water for n, g in grams.items() if catalog[n].kind == "egg"
        ) / sum(grams.values())
        phi = min(0.60, phi + 0.65 * share * (1 - exp(-whip_s / 120)))
    density = (1 - phi) / condensed
    warning = None
    if assays.density_g_ml is not None:
        density = assays.density_g_ml
        if density > 1 / condensed:
            # Nonideal mixing volume is unknown: no physically positive air
            # fraction can be inferred. Use measured volume as condensed and
            # flag the zero-air lower bound, not a fictitious negative gas.
            condensed = 1 / density
            warning = "Measured density exceeds additive condensed-volume estimate; zero-air bound used, degassed measurement needed."
    return density, condensed, warning


def measured_hb(r, cold, temp, setting, assays):
    _, k, n, y = hb(r, 50.0, setting)
    _, k0, n0, y0 = hb(cold, 50.0)
    if assays.K_Pa_sn is not None:
        k *= assays.K_Pa_sn / k0
    if assays.n is not None:
        n = float(np.clip(n + assays.n - n0, 0.10, 1.0))
    # Use continuous hot yield instead of a hard switch. Where measured,
    # transfer the measured cold offset, not the generic cold yield.
    y = (assays.yield_Pa if assays.yield_Pa is not None else y0) + max(0.0, y - y0)
    gp = r["G_storage"]
    if assays.Gp_Pa is not None:
        gp = max(0.0, gp - cold["G_storage"]) + assays.Gp_Pa
    if assays.curve:
        a = np.asarray(assays.curve, float)
        k = float(np.exp(np.interp(temp, a[:, 0], np.log(a[:, 1]))))
        n, y, gp = (float(np.interp(temp, a[:, 0], a[:, i])) for i in (2, 3, 4))
    return k, n, y, gp


@dataclass
class VentedBubbles:
    population: Bubbles
    open_ml: float = 0.0
    ruptured_mol: float = 0.0
    # Pore-opening hazard priors. Not measured material properties.
    opening_phi: float = 0.54
    opening_width: float = 0.08
    opening_rate_s: float = 0.04

    @classmethod
    def seed(cls, air, t):
        return cls(Bubbles.seed(air, t))

    @property
    def air(self):
        return self.population.air

    @property
    def co2(self):
        return self.population.co2

    def volume(self, temp):
        return self.population.volume(temp) + self.open_ml

    def advance(
        self,
        release,
        temp,
        eta,
        yield_pa,
        depth_m,
        setting,
        stability,
        dt,
        condensed_ml,
        gp,
    ):
        b = self.population
        r = b.radii(temp)
        interface = b.number * r * r
        share = (
            interface / interface.sum()
            if interface.sum() > 0
            else np.array([0.25, 0.5, 0.25])
        )
        b.co2 += release * share
        r = b.radii(temp)
        closed = b.volume(temp)
        phi = (closed + self.open_ml) / max(condensed_ml + closed + self.open_ml, 1e-12)
        # Smooth yield arrest: residual mobility even when buoyancy < yield.
        stress = 1000 * 9.81 * r
        mobility = 1 / (1 + (yield_pa / np.maximum(stress, 1e-12)) ** 2)
        velocity = 2 * 1000 * 9.81 * r * r / (9 * max(0.02, eta)) * mobility
        # Coalescence reduces number, never gas moles.
        coll = 0.03 * (1 - 0.8 * stability) * pi * (2 * r) ** 2 * 0.2 * velocity
        b.number /= 1 + dt * coll * b.number / max(closed * 1e-6, 1e-12) * (1 - setting)
        # Crowded bubbles open shared walls. Gel setting permits a persistent
        # ambient-filled pore rather than requiring retained source gas.
        crowd = 1 / (
            1
            + exp(
                float(np.clip((self.opening_phi - phi) / self.opening_width, -50, 50))
            )
        )
        wall = 2 * SIGMA / np.maximum(r, 1e-9)
        stress_ratio = wall / (wall + max(0.0, gp) + 1.0)
        hazard = (
            self.opening_rate_s
            * crowd
            * (0.35 + 0.65 * stress_ratio)
            * (1 + 0.5 * (1 - stability))
        )
        vent = velocity / max(depth_m, 1e-5) * (1 - setting) + 0.001 * (1 - setting)
        # First remove rising gas; then rupture. Both populations have a
        # labeled-air/CO2 ledger; open pores contain untracked ambient air.
        survival = np.exp(-dt * vent)
        b.air *= survival
        b.co2 *= survival
        b.number *= survival
        before = b.volume(temp)
        mol_before = float((b.air + b.co2).sum())
        remain = np.exp(-dt * hazard)
        b.air *= remain
        b.co2 *= remain
        b.number *= remain
        self.ruptured_mol += mol_before - float((b.air + b.co2).sum())
        # Only a set network retains the opened void. Slow collapse of weak
        # structure; no new volume created by opening a bubble.
        support = setting**2
        self.open_ml = (
            self.open_ml + max(0.0, before - b.volume(temp)) * support
        ) * exp(-dt * 0.01 * (1 - setting))
