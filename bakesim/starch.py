"""Conditional model for aqueous wheat starch/protein mixtures (not batter)."""

import csv

import numpy as np

from .materials import ROOT

TARGETS = ("peak_cp", "enthalpy_j_g", "onset_C")


def records():
    with open(ROOT / "starch_protein.csv") as f:
        return [
            (
                r["protein"],
                float(r["percent"]),
                np.array([float(r[k]) for k in TARGETS]),
                np.array([float(r["control_" + k]) for k in TARGETS]),
            )
            for r in csv.DictReader(f)
        ]


def effect(actual, control):
    a, c = np.asarray(actual), np.asarray(control)
    return np.r_[np.log(a[:2] / c[:2]), a[2] - c[2]]


def apply(control, delta):
    c = np.asarray(control, float)
    if c.shape != (3,) or not np.isfinite(c).all() or min(c[:2]) <= 0:
        raise ValueError("Supply positive matched starch-only control measurements")
    return np.r_[c[:2] * np.exp(delta[:2]), c[2] + delta[2]]


def predict(train, protein, percent, control, method="protein"):
    if method not in {"none", "pooled", "protein"} or not 10 <= percent <= 30:
        raise ValueError("Supported protein fractions: 10–30%; known method required")
    if method == "none":
        return apply(control, np.zeros(3))
    rows = [r for r in train if method == "pooled" or r[0] == protein]
    levels = sorted({r[1] for r in rows})
    if len(levels) < 2:
        raise ValueError("Need two training levels for this protein")
    deltas = np.array(
        [
            np.mean([effect(a, c) for _, p, a, c in rows if p == level], axis=0)
            for level in levels
        ]
    )
    design = np.column_stack([np.ones(len(levels)), levels])
    fit = np.linalg.lstsq(design, deltas, rcond=None)[0]
    return apply(control, np.array([1, percent]) @ fit)
