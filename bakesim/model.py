"""Two thermal nodes, one moisture reservoir, and irreversible setting."""

from dataclasses import astuple, dataclass
from math import pi

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit

from .materials import HEATS

LATENT = 2.257e6  # J/kg
TIMES = np.arange(30, 241, 30)


@dataclass(frozen=True)
class Process:
    mass_g: float = 110.0
    diameter_mm: float = 180.0
    thickness_mm: float = 3.0
    plate_C: float = 230.0
    power_W: float = 947.0
    initial_C: float = 20.0
    air_C: float = 20.0

    def __post_init__(self):
        v = astuple(self)
        if not np.isfinite(v).all() or min(v[:3]) <= 0 or self.power_W < 0:
            raise ValueError("Invalid geometry, mass, temperature or power")
        if (
            min(self.air_C, self.initial_C, self.plate_C) < 0
            or max(self.air_C, self.initial_C) > 100
            or self.plate_C > 320
        ):
            raise ValueError("Outside cooking temperature range")


# h_late, excess h before setting (W/m² K), k (W/m K), evaporation flux (kg/m² s)
START = np.array([68.0, 95.0, 0.50, 0.004])
LOW = np.array([8.0, 2.0, 0.16, 0.0004])
HIGH = np.array([220.0, 400.0, 1.2, 0.012])


def solve(composition, parameters, times=TIMES, process=Process(), *, rtol=1e-7):
    """Rows: lower °C, upper °C, lost kg, set fraction, net heat into food J."""
    c = np.asarray(composition, float)
    times = np.asarray(times, float)
    params = np.asarray(parameters, float)
    if c.shape != (6,) or not np.isclose(c.sum(), 1) or c.min() < 0 or not 0 < c[0] < 1:
        raise ValueError("Expected a normalized wet batter with dry solids")
    if params.shape != (4,) or not np.isfinite(params).all() or params.min() <= 0:
        raise ValueError("Four positive finite transport coefficients required")
    if (
        times.ndim != 1
        or not times.size
        or not np.isfinite(times).all()
        or times[0] < 0
        or np.any(np.diff(times) <= 0)
        or times[-1] <= 0
    ):
        raise ValueError("Supply increasing, nonnegative times ending after zero")
    p = process
    area = pi * (p.diameter_mm / 2000) ** 2
    mass = p.mass_g / 1000
    water = mass * c[0]
    capacity = mass * (c @ HEATS)
    late, extra, k, flux = params
    link = 2 * k * area / (p.thickness_mm / 1000)

    def rates(t, y):
        bottom, top, lost, set_fraction, _ = y
        heat_in = min(
            p.power_W, area * (late + extra * (1 - set_fraction)) * (p.plate_C - bottom)
        )
        through = link * (bottom - top)
        to_air = 12 * area * (top - p.air_C)
        # Lumped escape of vapor formed at the hot face as the layer heats.
        availability = max(0, 1 - lost / water)
        evap = area * flux * expit((top - 61) / 8) * availability
        # Phenomenological conversion, not an assay of denatured protein.
        setting = expit((bottom - 72) / 5) * (1 - set_fraction) / 15
        half_capacity = (capacity - lost * HEATS[0]) / 2
        return [
            (heat_in - through - LATENT * evap) / half_capacity,
            (through - to_air) / half_capacity,
            evap,
            setting,
            heat_in - to_air,
        ]

    solution = solve_ivp(
        rates,
        (0, times[-1]),
        [p.initial_C, p.initial_C, 0, 0, 0],
        t_eval=times,
        method="DOP853",
        rtol=rtol,
        atol=[1e-7, 1e-7, 1e-12, 1e-9, 1e-5],
        max_step=5.0,
    )
    if not solution.success or not np.isfinite(solution.y).all():
        raise ArithmeticError(solution.message)
    return solution.y.T


def predict(composition, parameters, times=TIMES, process=Process()):
    states = solve(composition, parameters, times, process)
    return np.column_stack([states[:, 1], states[:, 2] * 1e5 / process.mass_g])
