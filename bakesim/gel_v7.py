"""Ingredient-resolved thermal gelation and microstructure records.

Starch DSC windows and swelling (independent starch assays); measured flour
blend overrides carry own basis. Pure-water data are lot proxies for batter.
"""

from dataclasses import dataclass
from math import isfinite

import numpy as np

from .physics_v5 import kinetics, protein_kind


@dataclass(frozen=True)
class StarchAssay:
    onset_C: float
    peak_C: float
    end_C: float
    enthalpy_J_g: float
    swelling_g_g: float = 8.2
    # Flour particle size is not starch granule size.
    granule_um: float | None = None
    source: str = ""
    enthalpy_basis: str = "starch"

    def __post_init__(self):
        if not (
            self.onset_C < self.peak_C < self.end_C
            and self.enthalpy_J_g > 0
            and self.swelling_g_g > 0
            and self.source
        ):
            raise ValueError("Invalid or unsourced starch assay")
        if self.enthalpy_basis not in ("starch", "dry_flour"):
            raise ValueError("Unknown enthalpy basis")
        if self.granule_um is not None and not (
            isfinite(self.granule_um) and self.granule_um > 0
        ):
            raise ValueError("Invalid granule size")


S23 = "Foods 2023 12 2281 Tables 2-3; granule D50 wheat/maize/tapioca Star 2023 doi:10.1002/star.202300143"
STARCH_ASSAYS = {
    "wheat": StarchAssay(53.1, 58.6, 63.5, 10.7, 8.2, 20.83, S23),
    "corn": StarchAssay(63.1, 68.7, 75.3, 12.4, 7.0, 13.14, S23),
    "rice": StarchAssay(67.9, 74.9, 80.4, 13.0, 12.5, None, S23),
    "waxy_rice": StarchAssay(57.5, 66.5, 77.0, 16.2, 12.4, None, S23),
    "tapioca": StarchAssay(61.3, 65.9, 72.5, 14.6, 7.7, 12.37, S23),
    "potato": StarchAssay(57.4, 61.4, 66.6, 18.0, 4.3, None, S23),
    "waxy_maize": StarchAssay(63.4, 69.0, 76.4, 15.7, 4.4, None, S23),
}


def starch_kind(name, m):
    for kind in (
        "waxy_rice",
        "waxy_maize",
        "tapioca",
        "potato",
        "rice",
        "corn",
        "maize",
    ):
        if kind in name:
            return "corn" if kind == "maize" else kind
    if m.kind == "wheat":
        return "wheat"
    return None


def starch_population(grams, catalog, assays, thermal=True, micro=True):
    rows = []
    total = sum(grams.values())
    for name, g in grams.items():
        m = catalog[name]
        weight = g / total * m.starch
        if not weight:
            continue
        s = assays.get(name) or STARCH_ASSAYS.get(starch_kind(name, m))
        peak = m.peak_C or 67.0
        if s is None or not thermal:
            lo, mid, hi, dh = peak - 8, peak, peak + 8, 0.0
        else:
            lo, mid, hi, dh = s.onset_C, s.peak_C, s.end_C, s.enthalpy_J_g
        # If enthalpy measured per dry flour, convert weighting correctly.
        hmass = (
            g / total * (1 - m.water)
            if s is not None and s.enthalpy_basis == "dry_flour"
            else weight
        )
        # Granule hydration diffusion timescale; cross-lot transfer, not measured kinetics.
        tau = 15.0
        swell = 1.0
        if micro and s is not None:
            if s.granule_um is not None:
                tau *= float(np.clip((s.granule_um / 20.83) ** 2, 0.35, 3.0))
            swell = float(np.clip(s.swelling_g_g / 8.2, 0.5, 1.6))
        if micro and m.damaged_starch_pct is not None:
            tau /= 1 + m.damaged_starch_pct / 10
        rows.append((weight, lo, mid, hi, dh, hmass, tau, swell))
    return np.asarray(rows).reshape(-1, 8)


def starch_step(state, pop, temps, free, dt, sugar_ratio, heat, mass):
    if not len(pop):
        return state, 0.0, 0.0, 0.0
    # Continuous triangular-window progress, with sugar raising the transition.
    t = temps[None, :] - 12 * sugar_ratio
    lo, mid, hi = pop[:, 1, None], pop[:, 2, None], pop[:, 3, None]
    a = np.where(
        t < mid,
        0.5 * np.clip((t - lo) / (mid - lo), 0, 1),
        0.5 + 0.5 * np.clip((t - mid) / (hi - mid), 0, 1),
    )
    delta = np.maximum(0, a - state) * -np.expm1(-dt * free / pop[:, 6, None])
    # Only consume latent heat when locally available; carry latent in heat ledger.
    q = (delta * pop[:, 4, None] * pop[:, 5, None]).sum(axis=0) * mass / len(temps)
    from .spatial_v6 import CP_REF

    c = heat.masses @ CP_REF
    avail = c * np.maximum(0, heat.temperature - heat.initial_C)
    scale = np.minimum(1, avail / np.maximum(q, 1e-20))
    delta *= scale
    q *= scale
    heat.temperature -= q / c
    heat.exhaust_J += float(q.sum())
    state += delta
    raw = float(np.dot(pop[:, 0], state.mean(axis=1)) / max(pop[:, 0].sum(), 1e-12))
    swollen = float(
        np.dot(pop[:, 0] * pop[:, 7], state.mean(axis=1)) / max(pop[:, 0].sum(), 1e-12)
    )
    return state, raw, swollen, float(q.sum())


# Gelation onsets from Kornet et al. 2021 at 15 wt% dry matter, pH7.
# G' values are final heat/cool endpoints; no claim that they are hot gel moduli.
# Use relative firmness only to scale a prior hot contribution.
PROTEIN_ASSAYS = {"whey": (80.0, 7000.0), "pea": (65.0, 2000.0)}


def protein_population(grams, catalog):
    base = kinetics(grams, catalog)
    rows = []
    i = 0
    for name, g in grams.items():
        m = catalog[name]
        if not g * m.protein:
            continue
        local = kinetics({name: g}, catalog)
        for _ in local:
            row = base[i].copy()
            i += 1
            kind = protein_kind(name, m)
            if kind in PROTEIN_ASSAYS:
                onset, stiff = PROTEIN_ASSAYS[kind]
                row[1] = (
                    onset + 5
                )  # ramp midpoint prior, distinct from DSC denaturation
                row[3] *= (stiff / 7000) ** 0.25
            elif kind == "egg":
                # Egg 25% solids alone: EW 70 C, whole egg 80 C.
                # Diluted batter concentration/sugar shift remains uncertain.
                onset = 70 if "white" in name else 80
                row[1] = 0.5 * row[1] + 0.5 * (onset + 4)
            rows.append(row)
    return np.asarray(rows).reshape(-1, 5)
