"""Fold-local initial batter viscosity estimator, not a rheometer model."""

import numpy as np

from .fit import features, ridge


def estimate(train, viscosities, query):
    x = np.array([features(c) for c in train])
    eta = np.asarray(viscosities, float)
    if (
        eta.shape != (len(x),)
        or not len(x)
        or not np.isfinite(eta).all()
        or eta.min() <= 0
    ):
        raise ValueError("Expected positive training viscosities")
    logs = np.log(eta)
    return float(
        np.exp(np.clip(ridge(x, logs, features(query)), logs.min(), logs.max()))
    )
