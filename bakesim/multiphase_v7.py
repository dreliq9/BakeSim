"""Conservative reduced-order gas/liquid partition and open-pore mechanics.

Pressure equilibrium and local steam formation are scenario closures, not CFD.
Henry solubility uses NIST water data; high-temperature extrapolation and
finite-rate transfer in batter are not independently calibrated.
"""

from dataclasses import dataclass
from math import exp, pi

import numpy as np

from .physics_v5 import P_ATM, RGAS, SIGMA, Bubbles
from .spatial_v6 import CP_REF
from .thermal_v4 import LATENT

MW_WATER = 0.01801528  # kg/mol


def saturation_pa(temp):
    """Buck water vapor pressure (Pa); bound to liquid range."""
    t = float(np.clip(temp, 0, 100))
    return 611.21 * exp((18.678 - t / 234.5) * t / (257.14 + t))


def henry(temp):
    """mol CO2/(kg water bar); physical dissolved CO2, not bicarbonate."""
    return 0.035 * exp(
        2400 * (1 / (273.15 + float(np.clip(temp, 0, 100))) - 1 / 298.15)
    )


def vapor_transfer(heat, requested_mol):
    """Move liquid into/out of vapor with an explicit latent enthalpy ledger.

    Positive is evaporation; negative condensation. Use a uniform specific
    enthalpy for bubble vapor (at 100 C); heat.exhaust_J includes net internal
    phase transfer, separated by the solver from external vapor exhaust.
    """
    m = heat.masses
    c = m @ CP_REF
    e = c * (heat.temperature - heat.initial_C)
    hv = LATENT + CP_REF[0] * (100 - heat.initial_C)
    dm = requested_mol * MW_WATER
    if dm >= 0:
        # Never take more liquid or energy than exists locally.
        capacity = np.minimum(m[:, 0], np.maximum(e, 0) / hv)
        total = float(capacity.sum())
        dm = min(dm, total)
        transfer = dm * capacity / max(total, 1e-30)
    else:
        # Condensate released to colder cells; finite temperatures and exact mass.
        weights = np.maximum(1.0, 100 - heat.temperature)
        transfer = dm * weights / weights.sum()
    m[:, 0] -= transfer
    e -= transfer * hv
    heat.temperature = heat.initial_C + e / (m @ CP_REF)
    heat.exhaust_J += float(transfer.sum()) * hv
    return float(transfer.sum()) / MW_WATER


@dataclass
class MultiphaseBubbles:
    number: np.ndarray
    air: np.ndarray
    co2: np.ndarray
    vapor: np.ndarray
    dissolved: float = 0.0
    open_ml: float = 0.0
    ruptured_mol: float = 0.0
    escaped_co2: float = 0.0
    escaped_vapor: float = 0.0
    escaped_air: float = 0.0
    pressure_pa: float = P_ATM
    # Unmeasured finite-rate scenario parameters.
    transfer_s: float = 10.0
    vapor_s: float = 2.0

    @classmethod
    def seed(cls, air, temp):
        b = Bubbles.seed(air, temp)
        return cls(b.number, b.air, b.co2, np.zeros(3))

    def radii(self, temp):
        moles = (self.air + self.co2 + self.vapor) / np.maximum(self.number, 1e-20)
        rhs = moles * RGAS * (temp + 273.15) / (4 * pi / 3)
        r = np.cbrt(rhs / self.pressure_pa)
        for _ in range(5):
            r -= (self.pressure_pa * r**3 + 2 * SIGMA * r * r - rhs) / np.maximum(
                3 * self.pressure_pa * r * r + 4 * SIGMA * r, 1e-30
            )
        return np.maximum(0, r)

    def volume(self, temp):
        return (
            float(np.dot(self.number, 4 * pi / 3 * self.radii(temp) ** 3) * 1e6)
            + self.open_ml
        )

    def partition(self, release, temp, water_kg, activity, heat, dt):
        """Conservative transfer between dissolved CO2 and gas; steam uses heat."""
        self.dissolved += release
        total_co2 = self.dissolved + float(self.co2.sum())
        # Equilibrium n_d = H*m_w*p_CO2, p_CO2 = p_dry*n_g/(air+n_g).
        # Stable closed-form root of x^2+(air+H-T)x-T*air=0 for gas CO2.
        air = float(self.air.sum())
        pv = min(0.85 * self.pressure_pa, activity * saturation_pa(temp))
        pdry = max(0, self.pressure_pa - pv)
        h = henry(temp) * water_kg * pdry / 1e5
        b = air + h - total_co2
        disc = (b * b + 4 * total_co2 * air) ** 0.5
        eq = (
            2 * total_co2 * air / (disc + b)
            if b > 0 and disc + b > 0
            else (disc - b) / 2
        )
        eq = min(total_co2, max(0.0, eq))
        change = (eq - self.co2.sum()) * -np.expm1(-dt / self.transfer_s)
        if change >= 0:
            r = self.radii(temp)
            interface = self.number * r * r
            shares = (
                interface / interface.sum()
                if interface.sum() > 0
                else np.array([0.25, 0.5, 0.25])
            )
            self.co2 += change * shares
        elif self.co2.sum() > 0:
            self.co2 *= max(0.0, 1 + change / self.co2.sum())
        self.dissolved = max(0.0, self.dissolved - change)
        # Discrete population cannot have fewer than one live bubble per class.
        # A tiny gas-bearing class can nucleate one cell instead of an infinite radius.
        self.number = np.where(
            self.air + self.co2 + self.vapor > 1e-20,
            np.maximum(1.0, self.number),
            self.number,
        )
        dry_total = self.air + self.co2
        target = dry_total * pv / max(pdry, 1e-20)
        delta = (target - self.vapor) * -np.expm1(-dt / self.vapor_s)
        # Condense first, then evaporate, so mixed signs cannot hide energy transfers.
        for positive in (False, True):
            change = np.maximum(delta, 0) if positive else np.minimum(delta, 0)
            request = float(change.sum())
            if request:
                actual = vapor_transfer(heat, request)
                self.vapor += change * (actual / request)
        self.vapor = np.maximum(0, self.vapor)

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
        heat,
        water_kg,
        activity,
    ):
        # Elastic overpressure is a bounded scenario closure; no measured strain.
        self.pressure_pa = P_ATM + min(0.4 * P_ATM, 2 * gp * setting)
        self.partition(release, temp, water_kg, activity, heat, dt)
        r = self.radii(temp)
        closed = self.volume(temp) - self.open_ml
        phi = (closed + self.open_ml) / max(condensed_ml + closed + self.open_ml, 1e-12)
        stress = 1000 * 9.81 * r
        mobility = 1 / (1 + (yield_pa / np.maximum(stress, 1e-12)) ** 2)
        velocity = 2 * 1000 * 9.81 * r * r / (9 * max(0.02, eta)) * mobility
        coll = 0.03 * (1 - 0.8 * stability) * pi * (2 * r) ** 2 * 0.2 * velocity
        self.number /= 1 + dt * coll * self.number / max(closed * 1e-6, 1e-12) * (
            1 - setting
        )
        crowd = 1 / (1 + exp(float(np.clip((0.54 - phi) / 0.08, -50, 50))))
        wall = 2 * SIGMA / np.maximum(r, 1e-9)
        hazard = (
            0.04
            * crowd
            * (0.35 + 0.65 * wall / (wall + max(0, gp) + 1))
            * (1 + 0.5 * (1 - stability))
        )
        vent = velocity / max(depth_m, 1e-5) * (1 - setting) + 0.001 * (1 - setting)
        for rate, rupture in ((vent, False), (hazard, True)):
            before = self.volume(temp)
            survival = np.exp(-dt * rate)
            old_air, old_co2, old_vapor = (
                float(self.air.sum()),
                float(self.co2.sum()),
                float(self.vapor.sum()),
            )
            self.air *= survival
            self.co2 *= survival
            self.vapor *= survival
            self.number *= survival
            da, dc, dv = (
                old_air - float(self.air.sum()),
                old_co2 - float(self.co2.sum()),
                old_vapor - float(self.vapor.sum()),
            )
            self.escaped_air += da
            self.escaped_co2 += dc
            self.escaped_vapor += dv
            if rupture:
                self.ruptured_mol += da + dc + dv
                self.open_ml += max(0, before - self.volume(temp)) * setting**2
        self.open_ml *= exp(-dt * 0.01 * (1 - setting))
