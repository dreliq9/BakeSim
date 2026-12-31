"""Fresh source-specific formulations. No target outcomes required to construct recipes."""

import csv
from dataclasses import dataclass

from .materials import ROOT
from .mechanics import Process


@dataclass(frozen=True)
class Case:
    study: str
    name: str
    family: str
    percent: float
    grams: dict
    process: Process


def _pulse():
    with (ROOT / "pulse_recipes_v3.csv").open() as f:
        return {
            r["case"]: {
                k: float(r[k])
                for k in (
                    "wheat",
                    "water",
                    "oil",
                    "powder",
                    "sugar",
                    "salt",
                    "baking_powder",
                )
            }
            for r in csv.DictReader(f)
        }


PULSE = _pulse()


def make_case(study, case, family, percent):
    x = percent / 100.0
    if study == "pulse":
        grams = PULSE[case].copy()
        grams["pulse_" + case] = grams.pop("powder")
        p = Process(duration_s=300, mixing_s=120, pour_ml=40, heating_tau_s=60)
    elif study == "grain":
        # AACC 10-80.01 reconstruction using published 2019 implementation.
        grams = {
            "grain_FWF": 175 * (1 - x),
            "sugar": 22.5,
            "baking_powder": 7.46,
            "salt": 2.6,
            "oil": 11.0,
        }
        if x:
            grams["grain_" + family] = 175 * x
        grams["water"] = sum(grams.values()) * 242 / 210
        p = Process(duration_s=180, mixing_s=20, pour_ml=44, heating_tau_s=45)
    elif study == "cake":
        grams = {
            "cake_rice": 350 * (1 - x),
            "sugar": 315,
            "milk": 210,
            "egg": 175,
            "oil": 105,
            "baking_powder": 10.5,
        }
        if x:
            grams["cake_" + family] = 350 * x
        p = Process(
            duration_s=1500,
            mixing_s=600,
            heating_tau_s=240,
            pour_ml=None,
            mass_g=185,
            pan_area_cm2=15.9 * 11.9,
        )
    elif study == "dough":
        grams = {"dough_wheat": 100 * (1 - x), "water": 54.0}
        if x:
            grams["dough_" + family] = 100 * x
        p = Process(
            duration_s=900,
            mixing_s=480,
            heating_tau_s=240,
            wet_peak_C=90,
            pour_ml=None,
            mass_g=75,
            pan_area_cm2=50.0,
            mechanical_leavening=False,
        )
    else:
        raise ValueError("Unknown study")
    return Case(study, case, family, percent, grams, p)


def load_cases():
    """Return input records and target data separately."""
    cases, targets = {}, {}
    with (ROOT / "endpoints_v3.csv").open() as f:
        for row in csv.DictReader(f):
            study, case, family = row.pop("study"), row.pop("case"), row.pop("family")
            pct = float(row.pop("replace_pct"))
            key = study + ":" + case
            if key in cases or None in row:
                raise ValueError("Invalid dataset row")
            cases[key] = make_case(study, case, family, pct)
            targets[key] = {k: float(v) for k, v in row.items() if v}
    return cases, targets
