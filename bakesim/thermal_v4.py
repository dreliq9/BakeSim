"""Wet-core enthalpy and water balance using Choi–Okos food correlations.

Temperature is a lumped wet-core approximation. Conductance, vapor-transfer,
and surface geometry remain modeling assumptions, not measured boundary data.
"""

from dataclasses import dataclass
from math import exp, isfinite

import numpy as np

# Order: water, protein, fat, carbohydrates, fiber, ash (SI units).
# Choi & Okos (1986), reproduced in ASHRAE Handbook Ch. 19, Table 1.
CP = np.array(
    [
        [4176.2, -0.0909, 0.0054731],
        [2008.2, 1.2089, -0.0013129],
        [1984.2, 1.4733, -0.0048008],
        [1548.8, 1.9625, -0.0059399],
        [1845.9, 1.8306, -0.0046509],
        [1092.6, 1.8896, -0.0036817],
    ]
)
K = np.array(
    [
        [0.57109, 0.0017625, -0.0000067036],
        [0.17881, 0.0011958, -0.0000027178],
        [0.18071, -0.00027604, -0.00000017749],
        [0.20141, 0.0013874, -0.0000043312],
        [0.18331, 0.0012497, -0.0000031683],
        [0.32962, 0.0014011, -0.0000029069],
    ]
)
# Approximate constituent densities at room temperature; fixed for mixing law.
RHO = np.array([997.0, 1330.0, 926.0, 1599.0, 1311.0, 2424.0])
LATENT = 2.257e6  # J/kg at atmospheric boiling point


@dataclass(frozen=True)
class Boundary:
    """Heat exchange on both faces of the batter.

    With oven=True both faces see air at air_C through air_W_m2K, and
    plate_C and contact_W_m2K are unused.
    """

    plate_C: float = 190.0
    air_C: float = 25.0
    contact_W_m2K: float = 100.0
    air_W_m2K: float = 12.0
    relative_humidity: float = 0.5
    oven: bool = False

    def __post_init__(self):
        if not all(
            map(
                isfinite,
                (
                    self.plate_C,
                    self.air_C,
                    self.contact_W_m2K,
                    self.air_W_m2K,
                    self.relative_humidity,
                ),
            )
        ) or not (
            0 < self.plate_C <= 300
            and 0 < self.air_C <= 300
            and self.contact_W_m2K > 0
            and self.air_W_m2K > 0
            and 0 <= self.relative_humidity <= 1
        ):
            raise ValueError("Invalid thermal boundary")


def properties(masses, temperature_C):
    """Mass-weighted cp; harmonic/parallel conductivity bounds (W/m K)."""
    m = np.asarray(masses, float)
    t = temperature_C
    if (
        m.shape != (6,)
        or not np.isfinite(m).all()
        or min(m) < 0
        or m.sum() <= 0
        or not 0 <= t <= 150
    ):
        raise ValueError("Invalid component masses or correlation temperature")
    q = np.array([1, t, t * t])
    cp = float(m @ (CP @ q) / m.sum())
    v = m / RHO
    v /= v.sum()
    k = K @ q
    low = 1 / float(v @ (1 / k))
    high = float(v @ k)
    return cp, low, high


def enthalpies(t, origin):
    """Integrals of the cp correlations, relative to initial temperature."""
    return CP @ np.array(
        [t - origin, (t * t - origin * origin) / 2, (t**3 - origin**3) / 3]
    )


def vapor_density(t):
    """Approximate saturated vapor density, kg/m³ (Magnus + ideal gas)."""
    t = min(100.0, max(0.0, t))
    pressure = 610.94 * exp(17.625 * t / (t + 243.04))
    return pressure / (461.5 * (273.15 + t))


@dataclass
class HeatState:
    masses: np.ndarray
    initial_C: float
    temperature_C: float
    initial_water_kg: float
    input_J: float = 0.0
    exhaust_J: float = 0.0

    @classmethod
    def from_recipe(cls, grams, catalog, mass_g, initial_C):
        masses = np.zeros(6)
        total = sum(grams.values())
        for name, g in grams.items():
            m = catalog[name]
            # Unmeasured non-fiber/starch residual is assigned to carbohydrate,
            # except salt and baking powder; no inferred ash for other items.
            ash = m.other if name in {"salt", "baking_powder"} else 0.0
            masses += (
                g
                / total
                * mass_g
                / 1000
                * np.array(
                    [m.water, m.protein, m.fat, m.starch + m.other - ash, m.fiber, ash]
                )
            )
        return cls(masses, initial_C, initial_C, float(masses[0]))

    @property
    def lost_kg(self):
        return self.initial_water_kg - self.masses[0]

    @property
    def sensible_J(self):
        return float(self.masses @ enthalpies(self.temperature_C, self.initial_C))

    @property
    def residual_J(self):
        return self.input_J - self.exhaust_J - self.sensible_J

    def summary(self):
        return {
            "heat_input_J": self.input_J,
            "water_exhaust_enthalpy_J": self.exhaust_J,
            "sensible_J": self.sensible_J,
            "residual_J": self.residual_J,
            "water_loss_g": self.lost_kg * 1000,
        }

    def advance(self, boundary, *, area_cm2, height_mm, free_water_fraction, dt):
        if not (
            0 < area_cm2 and 0 < height_mm and 0 <= free_water_fraction <= 1 and 0 < dt
        ):
            raise ValueError("Invalid transport state")
        t = self.temperature_C
        _, kl, ku = properties(self.masses, t)
        k = (kl * ku) ** 0.5
        area = area_cm2 * 1e-4
        half = max(0.0005, height_mm / 2000)
        contact = boundary.air_W_m2K if boundary.oven else boundary.contact_W_m2K
        lower_C = boundary.air_C if boundary.oven else boundary.plate_C
        h = 1 / (1 / contact + half / k)
        upper = 1 / (1 / boundary.air_W_m2K + half / k)
        q = dt * area * (h * (lower_C - t) + upper * (boundary.air_C - t))
        old_energy = self.sensible_J
        saturation = vapor_density(t)
        # For a hot oven, ambient humidity means room-temperature inlet
        # humidity, not relative humidity at oven temperature.
        ambient = boundary.relative_humidity * vapor_density(min(25.0, boundary.air_C))
        mass_transfer = boundary.air_W_m2K / (1.2 * 1005)  # Lewis ~1 proxy
        dm = min(
            float(self.masses[0]),
            dt
            * area
            * mass_transfer
            * max(0, saturation - ambient)
            * free_water_fraction
            * self.masses[0]
            / self.initial_water_kg,
        )
        hv = LATENT + enthalpies(t, self.initial_C)[0]
        # No below-initial cooling in this wet cooking approximation.
        dm = min(dm, max(0, old_energy + q) / hv)
        self.masses[0] -= dm
        exhaust = float(dm * hv)
        target = old_energy + q - exhaust
        # At the wet boiling cap, surplus heat evaporates more water rather
        # than raising liquid temperature above 100 C.
        cap = 100.0 if self.masses[0] > 1e-12 else 150.0
        ecap = float(self.masses @ enthalpies(cap, self.initial_C))
        if target > ecap and cap == 100.0:
            extra = min(float(self.masses[0]), (target - ecap) / LATENT)
            self.masses[0] -= extra
            e = float(extra * (LATENT + enthalpies(100.0, self.initial_C)[0]))
            exhaust += e
            target -= e
            if self.masses[0] <= 1e-12:
                cap = 150.0
        if (
            target < -1e-8
            or target > self.masses @ enthalpies(cap, self.initial_C) + 1e-6
        ):
            raise ValueError("Thermal state outside wet-core correlation range")
        # Invert strictly increasing integrated sensible enthalpy.
        lo, hi = self.initial_C, cap
        for _ in range(36):
            mid = (lo + hi) / 2
            if self.masses @ enthalpies(mid, self.initial_C) < target:
                lo = mid
            else:
                hi = mid
        self.temperature_C = (lo + hi) / 2
        self.input_J += q
        self.exhaust_J += exhaust
