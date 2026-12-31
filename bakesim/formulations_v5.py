"""Fresh recipe inputs and ingredient measurements, independent of outcomes."""

from math import pi

from .formulations import Case
from .materials_v4 import CATALOG_V4
from .mechanics import Material, Process
from .thermal_v4 import Boundary

CATALOG_V5 = CATALOG_V4.copy()
# Only named measured fields are exact lot measurements; see docs/data-v05.md.
CATALOG_V5.update(
    {
        "cricket_wheat": Material(
            "wheat",
            0.145,
            0.1123,
            0.002,
            0.9 * 0.691,
            0.0211,
            flour_wac=1.60,
            source="B24 Tables 2,8; moisture and starch assumed",
        ),
        "cricket_powder": Material(
            "plant",
            0.0277,
            0.5511 * (1 - 0.0277),
            0.2283 * (1 - 0.0277),
            0,
            0.10,
            flour_wac=2.67,
            source="B24 Table 2 WAC; alternate lot DOI 10.3390/foods11142142 composition; fiber prior",
        ),
        "liquid_egg_white": Material(
            "egg",
            0.88,
            0.109,
            0.002,
            0,
            0,
            source="generic liquid egg white composition prior",
        ),
        "matos_rice": Material(
            "flour",
            0.1219,
            0.0722,
            0.01,
            0.70,
            0.02,
            source="M14 moisture/protein; other fractions priors",
        ),
        "matos_gluten": Material(
            "wheat",
            0.0923,
            0.7244,
            0.02,
            0,
            0.01,
            source="M14 moisture/protein; other fractions priors",
        ),
        "matos_soy": Material(
            "plant",
            0.0925,
            0.8049,
            0.01,
            0,
            0.01,
            source="M14 moisture/protein; other fractions priors",
        ),
        "matos_pea": Material(
            "plant",
            0.0445,
            0.7785,
            0.02,
            0,
            0.01,
            source="M14 moisture/protein; other fractions priors",
        ),
        "matos_casein": Material(
            "milk",
            0.0543,
            0.8454,
            0.01,
            0,
            0,
            source="M14 moisture/protein; other fractions priors",
        ),
        "matos_egg": Material(
            "egg",
            0.0683,
            0.7938,
            0.01,
            0,
            0,
            source="M14 moisture/protein; other fractions priors",
        ),
        "qpm": Material(
            "flour",
            0.072,
            0.0933,
            0.045,
            0.70,
            0.05,
            flour_wac=1.184,
            source="Q19 proximate and Table 2 WAC; starch/fiber priors",
        ),
        "qpm_casein": Material(
            "milk",
            0.05,
            0.805,
            0.02,
            0,
            0,
            source="Q19 80–81% protein range midpoint; composition priors",
        ),
        "qpm_whey": Material(
            "whey",
            0.05,
            0.805,
            0.02,
            0,
            0,
            source="Q19 80–81% protein range midpoint; composition priors",
        ),
        "qpm_soy": Material(
            "plant",
            0.05,
            0.805,
            0.02,
            0,
            0.01,
            source="Q19 80–81% protein range midpoint; composition priors",
        ),
        "qpm_egg": Material(
            "egg",
            0.05,
            0.805,
            0.02,
            0,
            0,
            source="Q19 80–81% protein range midpoint; composition priors",
        ),
        "margarine": Material(
            "other", 0.16, 0, 0.80, 0, 0, source="80% fat margarine composition prior"
        ),
        "xanthan": Material(
            "other",
            0.08,
            0,
            0,
            0,
            0.90,
            source="hydrocolloid composition prior; no calibrated viscosity effect",
        ),
    }
)
# Both engines receive identical assay data. WAC is not yield stress.


def inputs():
    cases = {}
    boundaries = {}
    process_extras = {}
    for name, wheat, cricket in (
        ("CP", 88, 0),
        ("AP10", 79.2, 8.8),
        ("AP20", 70, 18),
        ("AP30", 62, 26),
    ):
        key = "cricket:" + name
        cases[key] = Case(
            "cricket",
            name,
            "control" if not cricket else "cricket",
            100 * cricket / 88,
            {
                "cricket_wheat": wheat,
                "cricket_powder": cricket,
                "water": 82,
                "liquid_egg_white": 40,
                "sugar": 16,
                "salt": 3,
                "baking_powder": 3,
            },
            Process(duration_s=360, mixing_s=540, pour_ml=40),
        )
        boundaries[key] = Boundary()
        process_extras[key] = {"flip_s": 180, "whip_s": 540}
    for name, family in (
        ("No-Protein", "control"),
        ("VWG", "gluten"),
        ("SPI", "soy"),
        ("PPI", "pea"),
        ("EWP", "egg"),
        ("C", "casein"),
    ):
        key = "rice:" + name
        g = {
            "matos_rice": 100,
            "water": 100,
            "sugar": 75,
            "oil": 46,
            "baking_powder": 7,
            "salt": 1.5,
            "xanthan": 0.5,
        }
        if family != "control":
            g["matos_" + family] = 17.3
        yield_co2 = min(4 / 84.0066, 3 * 3 / 192.124) * 44.01 / 7
        cases[key] = Case(
            "rice",
            name,
            family,
            0 if family == "control" else 13,
            g,
            Process(
                duration_s=1200,
                mixing_s=600,
                mass_g=65,
                pour_ml=None,
                pan_area_cm2=pi * 3**2,
                co2_yield_g_per_g=yield_co2,
            ),
        )
        boundaries[key] = Boundary(air_C=180, oven=True)
        process_extras[key] = {}
    for name, family in (
        ("QPM", "control"),
        ("C", "casein"),
        ("WPI", "whey"),
        ("SPI", "soy"),
        ("EWP", "egg"),
        ("Wheat-EWP", "wheat_egg"),
    ):
        key = "maize:" + name
        g = {
            "wheat" if family == "wheat_egg" else "qpm": 50,
            "water": 68,
            "sugar": 52,
            "margarine": 24,
            "baking_powder": 3.8,
            "salt": 0.2,
            "xanthan": 0.25,
        }
        if family != "control":
            g["qpm_" + ("egg" if family == "wheat_egg" else family)] = 8.12
        yield_co2 = min(2.2 / 84.0066, 1.6 * 3 / 192.124) * 44.01 / 3.8
        cases[key] = Case(
            "maize",
            name,
            family,
            0 if family == "control" else 13,
            g,
            Process(
                duration_s=1050,
                mixing_s=240,
                mass_g=30,
                pour_ml=None,
                pan_area_cm2=pi * 2.5**2,
                co2_yield_g_per_g=yield_co2,
            ),
        )
        boundaries[key] = Boundary(air_C=190, oven=True)
        process_extras[key] = {}
    return cases, boundaries, process_extras
