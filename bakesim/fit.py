"""Identify a recipe independently, then transfer parameters between recipes."""

from functools import lru_cache

import numpy as np
from scipy.optimize import least_squares

from .model import HIGH, LOW, START, predict


@lru_cache(maxsize=128)
def _identify(fractions, observations):
    comp = np.asarray(fractions)
    target = np.asarray(observations)

    def residual(z):
        errors = (predict(comp, np.exp(z)) - target) / [2.0, 1.0]
        return np.r_[errors.ravel(), 0.25 * (z - np.log(START))]

    result = least_squares(
        residual,
        np.log(START),
        bounds=(np.log(LOW), np.log(HIGH)),
        diff_step=1e-4,
        max_nfev=100,
    )
    if not result.success:
        raise ArithmeticError(result.message)
    return tuple(result.x)


def identify(composition, observations):
    return np.array(_identify(tuple(composition), tuple(map(tuple, observations))))


def features(comp, viscosity=None):
    if viscosity is None:
        return np.asarray(comp)[[0, 2, 3, 4, 5]]
    if not np.isfinite(viscosity) or viscosity <= 0:
        raise ValueError("Expected positive measured viscosity in Pa s")
    return np.array([np.log(viscosity)])


def ridge(x, y, q):
    """Standardize using this training fold only, with unpenalized intercept."""
    x, y, q = map(np.asarray, (x, y, q))
    center = x.mean(axis=0)
    scale = x.std(axis=0)
    scale = np.where(scale < 1e-12, 1.0, scale)
    z = (x - center) / scale
    coefficients = np.linalg.solve(
        z.T @ z + len(z) * np.eye(z.shape[1]), z.T @ (y - y.mean(axis=0))
    )
    return y.mean(axis=0) + (q - center) / scale @ coefficients


def transfer(x, log_params, query):
    return np.clip(np.exp(ridge(x, log_params, query)), LOW, HIGH)
