"""Ingredient composition uses non-overlapping, as-sold mass fractions."""

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent
FIELDS = ("water", "ash", "fat", "protein", "fiber", "carb")
# Approximate constant heat capacities near room temperature [J/(kg K)].
HEATS = np.array([4180.0, 1130.0, 2010.0, 2030.0, 1880.0, 1590.0])


def load_library(path=ROOT / "ingredients.csv"):
    library = {}
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            name = row["name"]
            values = np.array([float(row[k]) for k in FIELDS])
            if (
                not name
                or name in library
                or not row["source"]
                or not np.all(np.isfinite(values))
                or np.min(values) < 0
                or abs(values.sum() - 100) > 1.01
            ):
                raise ValueError(f"Invalid composition or source for {name}")
            library[name] = values / values.sum()
    return library


LIBRARY = load_library()


def mix(grams, library=LIBRARY):
    """Return wet composition in FIELDS order. Ingredient weights are relative."""
    if not grams or set(grams) - library.keys():
        raise ValueError(f"Provide known ingredients from {sorted(library)}")
    weights = np.asarray(list(grams.values()), float)
    if (
        weights.ndim != 1
        or not np.isfinite(weights.sum())
        or weights.min() < 0
        or weights.sum() <= 0
    ):
        raise ValueError(
            "Weights must be finite, nonnegative and have a positive total"
        )
    return np.average([library[name] for name in grams], axis=0, weights=weights)


def study_mix(flour):
    return mix({flour: 26.77, "milk": 51.63, "egg": 21.03, "salt": 0.57})
