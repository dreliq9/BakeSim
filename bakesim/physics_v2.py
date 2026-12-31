"""Experimental coupled hydration/setting/thermal model with four fit parameters."""

from functools import lru_cache
from math import pi

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.special import expit

from .materials import HEATS, LIBRARY, mix
from .model import HIGH, LATENT, LOW, START, TIMES, Process

FLOURS = {"wheat", "spelt", "rice", "oats", "lentil", "corn", "chickpea"}
# These are illustrative engineering assumptions, not measured kinetics.
STARCH_FRACTION_OF_FLOUR_CARB = 0.9
STARCH_HEAT = 7400.0  # J/kg proxy starch
BIND_COEFFICIENTS = (0.3, 1.0, 0.3)  # kg/kg protein, fiber, converted starch
DEFAULT_PROCESS = Process()


def study_recipe(flour):
    return {flour: 26.77, "milk": 51.63, "egg": 21.03, "salt": 0.57}


def profile(grams):
    c = mix(grams)
    total = sum(grams.values())
    starch = sum(
        grams[k] / total * LIBRARY[k][5] * STARCH_FRACTION_OF_FLOUR_CARB
        for k in sorted(grams.keys() & FLOURS)
    )
    # Partition responsive protein into illustrative thermal classes.
    protein = np.zeros(3)
    for k, g in grams.items():
        amount = g / total * LIBRARY[k][3]
        if k == "egg":
            protein += amount * np.array([0.5, 0, 0.5])
        elif k in {"wpc80", "wpi90"}:
            protein[1] += amount
        elif k in {"milk", "mpc85", "mcc88"}:
            protein[1] += amount * (0.2 if k != "mcc88" else 0.05)
        else:
            protein[2] += amount
    return c, starch, protein


def solve(grams, parameters, times=TIMES, process=DEFAULT_PROCESS, *, rtol=1e-7):
    """Rows: bottom/top C, loss kg, starch/protein proxies, net heat J,
    integrated latent/reaction/sensible contributions J (energy ledger).
    """
    c, starch, protein = profile(grams)
    return solve_profile(c, starch, protein, parameters, times, process, rtol=rtol)


def solve_profile(
    c, starch, protein, parameters, times=TIMES, process=DEFAULT_PROCESS, *, rtol=1e-7
):
    """Same v2 ODE on a precomputed composition/thermal profile."""
    c = np.asarray(c, float)
    protein = np.asarray(protein, float)
    if (
        c.shape != (6,)
        or not np.isfinite(c).all()
        or c.min() < 0
        or not np.isclose(c.sum(), 1)
        or not np.isfinite(starch)
        or starch < 0
        or protein.shape != (3,)
        or not np.isfinite(protein).all()
        or protein.min() < 0
        or protein.sum() > c[3] + 1e-8
        or starch > c[5] + 1e-8
    ):
        raise ValueError("Invalid precomputed thermal profile")
    params = np.asarray(parameters, float)
    times = np.asarray(times, float)
    if not 0 < c[0] < 1:
        raise ValueError("Expected wet batter with dry solids")
    if params.shape != (4,) or not np.isfinite(params).all() or params.min() <= 0:
        raise ValueError("Four positive finite transport coefficients required")
    if (
        times.ndim != 1
        or not len(times)
        or not np.isfinite(times).all()
        or times[0] < 0
        or np.any(np.diff(times) <= 0)
        or times[-1] <= 0
    ):
        raise ValueError("Expected increasing nonnegative times ending after zero")
    p = process
    area = pi * (p.diameter_mm / 2000) ** 2
    mass = p.mass_g / 1000
    water = mass * c[0]
    capacity = mass * (c @ HEATS)
    late, extra, k, flux = params
    link = 2 * k * area / (p.thickness_mm / 1000)
    responsive = protein.sum()

    def sat(temp):
        t = np.clip(temp, 0, 100)
        return np.exp(17.625 * t / (t + 243.04))

    ambient_vapor = 0.5 * sat(p.air_C)
    vapor_scale = max(1e-9, sat(90) - 0.5 * sat(20))

    def rates(t, y):
        bottom, top, lost, a, b = y[:5]
        remaining = max(0, water - lost)
        binding = mass * (
            BIND_COEFFICIENTS[0] * c[3]
            + BIND_COEFFICIENTS[1] * c[4]
            + BIND_COEFFICIENTS[2] * starch * a
        )
        hydration = remaining / max(1e-15, remaining + binding)
        da = expit((bottom - 65) / 5) * (1 - a) * hydration / 15 if starch > 0 else 0
        db = (
            (protein @ expit((bottom - np.array([65, 75, 85])) / 7))
            / responsive
            * (1 - b)
            / 15
            if responsive > 0
            else 0
        )
        setting = (starch * a + responsive * b) / max(1e-15, starch + responsive)
        heat_in = min(
            p.power_W, area * (late + extra * (1 - setting)) * (p.plate_C - bottom)
        )
        through = link * (bottom - top)
        to_air = 12 * area * (top - p.air_C)
        evap = (
            area
            * flux
            * max(0, sat(top) - ambient_vapor)
            / vapor_scale
            * hydration
            * remaining
            / water
        )
        reaction = mass * starch * STARCH_HEAT * da
        half_capacity = (capacity - lost * HEATS[0]) / 2
        lower = heat_in - through - LATENT * evap - reaction
        upper = through - to_air
        return [
            lower / half_capacity,
            upper / half_capacity,
            evap,
            da,
            db,
            heat_in - to_air,
            LATENT * evap,
            reaction,
            lower + upper,
        ]

    solution = solve_ivp(
        rates,
        (0, times[-1]),
        [p.initial_C, p.initial_C, 0, 0, 0, 0, 0, 0, 0],
        t_eval=times,
        method="DOP853",
        rtol=rtol,
        atol=[1e-7, 1e-7, 1e-12, 1e-9, 1e-9, 1e-5, 1e-5, 1e-5, 1e-5],
        max_step=5.0,
    )
    if not solution.success or not np.isfinite(solution.y).all():
        raise ArithmeticError(solution.message)
    return solution.y.T


def predict(grams, parameters, times=TIMES, process=DEFAULT_PROCESS):
    s = solve(grams, parameters, times, process)
    return np.column_stack([s[:, 1], s[:, 2] * 1e5 / process.mass_g])


@lru_cache(maxsize=128)
def _identify(recipe, observations):
    def residual(z):
        errors = (predict(dict(recipe), np.exp(z)) - np.asarray(observations)) / [
            2.0,
            1.0,
        ]
        return np.r_[errors.ravel(), 0.25 * (z - np.log(START))]

    fit = least_squares(
        residual,
        np.log(START),
        bounds=(np.log(LOW), np.log(HIGH)),
        diff_step=1e-4,
        max_nfev=100,
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    return tuple(fit.x)


def identify(grams, observations):
    return np.array(
        _identify(tuple(sorted(grams.items())), tuple(map(tuple, observations)))
    )
