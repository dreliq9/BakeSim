"""Four fresh study groups, exact ingredient inputs separated from cooked labels."""

from dataclasses import replace
from math import pi

from .closures_v6 import BatterAssays
from .formulations import Case
from .formulations_v6 import CATALOG_V6
from .gel_v7 import StarchAssay
from .mechanics import Material, Process
from .thermal_v4 import Boundary

CATALOG_V7 = CATALOG_V6.copy()
CATALOG_V7.update(
    {
        "butter": Material(
            "other", 0.16, 0.006, 0.81, 0, 0, source="generic butter composition prior"
        ),
        "corn_starch": Material(
            "flour", 0.12, 0, 0, 0.875, 0, source="generic maize starch"
        ),
        "milk_thistle": Material(
            "plant",
            0.05,
            0.849,
            0.02,
            0,
            0.01,
            source="MTP24 measured protein; other fractions prior",
        ),
        "bran_pc1w": Material(
            "plant",
            0.036,
            0.791 * 0.964,
            0.01,
            0,
            0.03,
            whc=2.53,
            source="CM25 measured dry protein and WHC; moisture midpoint and other fractions prior",
        ),
        "bran_pc1s": Material(
            "plant",
            0.036,
            0.823 * 0.964,
            0.01,
            0,
            0.03,
            whc=2.27,
            source="CM25 measured dry protein and WHC; moisture midpoint and other fractions prior",
        ),
        "bran_pc2w": Material(
            "plant",
            0.036,
            0.86 * 0.964,
            0.01,
            0,
            0.03,
            whc=2.66,
            source="CM25 measured dry protein and WHC; moisture midpoint and other fractions prior",
        ),
        "finger_millet": Material(
            "flour",
            0.12,
            0.075,
            0.018,
            0.68,
            0.08,
            source="generic proximate prior, no lot analysis",
        ),
        "amaranth": Material(
            "flour",
            0.10,
            0.14,
            0.07,
            0.60,
            0.06,
            source="generic proximate prior, no lot analysis",
        ),
        "fos": Material(
            "other",
            0.04,
            0,
            0,
            0,
            0.90,
            source="FOS powder composition prior; no independent rheology",
        ),
    }
)
# Measurements performed on dry flour blends, not baked products. No cooked
# protein/moisture was used to estimate blend composition.
BLENDS = (
    ("Con", 24.3, 2620, 1195, 3205, 55.4, 61.9, 69.1, 7.0),
    ("MS-WR", 8.4, 1098, 336, 1307, 65.3, 72.2, 80.0, 6.7),
    ("MD-WR", 8.8, 1149, 291, 1537, 65.2, 72.2, 80.1, 5.7),
    ("MJ-WR", 9.6, 1003, 288, 1246, 65.4, 72.5, 80.9, 6.5),
    ("CS-WR", 6.1, 1551, 185, 2098, 64.2, 72.0, 80.1, 7.1),
    ("CY-WR", 8.0, 1498, 149, 2194, 65.4, 72.4, 82.4, 7.9),
    ("CO-WR", 7.8, 1770, 310, 2271, 65.6, 72.4, 80.5, 7.8),
)
BLEND_ASSAYS = {}
for name, amy, peak, breakdown, final, onset, tp, end, dh in BLENDS:
    id = "legume_" + name
    mat = (
        CATALOG_V6["wheat"]
        if name == "Con"
        else Material(
            "flour",
            0.12,
            0.15 if name.startswith("M") else 0.16,
            0.018,
            0.60,
            0.06,
            source="1:1 legume/waxy rice composition prior",
        )
    )
    CATALOG_V7[id] = replace(
        mat,
        peak_C=tp,
        amylose_pct=amy,
        rva_peak_rvu=peak / 12,
        rva_hold_rvu=(peak - breakdown) / 12,
        rva_final_rvu=final / 12,
        source="LW18 Table 1 flour-blend DSC, RVA, amylose; proximate prior",
    )
    BLEND_ASSAYS[id] = StarchAssay(
        onset, tp, end, dh, source="LW18 Table 1 dry blend", enthalpy_basis="dry_flour"
    )


def inputs():
    cases, bounds, extras, assays, controls = {}, {}, {}, {}, {}

    def add(study, name, control, g, p, b, assay=None, **extra):
        key = study + ":" + name
        cases[key] = Case(
            study,
            name,
            "control" if name == control else name,
            0 if name == control else 100,
            g,
            p,
        )
        bounds[key] = b
        extras[key] = extra
        assays[key] = assay
        controls[key] = study + ":" + control

    # CM25 Table 1 exact grams; 50g portions; cup diameter unreported.
    for name, eggs, water, pc, weight, dens in [
        ("Control", 144, 0, None, 0, 1.10),
        ("MC1", 72, 54, "bran_pc1w", 18, 1.14),
        ("MC2", 72, 63, "bran_pc1w", 9, 1.14),
        ("MC3", 72, 55, "bran_pc1s", 17, 1.14),
        ("MC4", 0, 127, "bran_pc2w", 17, 1.14),
    ]:
        g = {
            "wheat": 156,
            "egg": eggs,
            "sugar": 108,
            "oil": 90,
            "baking_powder": 6,
            "milk": 36,
            "water": water,
        }
        if pc:
            g[pc] = weight
        add(
            "bran",
            name,
            "Control",
            g,
            Process(
                duration_s=1500,
                mixing_s=240,
                mass_g=50,
                pour_ml=None,
                pan_area_cm2=pi * 2.75**2,
            ),
            Boundary(oven=True, air_C=180),
            BatterAssays(density_g_ml=dens),
        )
    # MTP24 method describes mixed 50:50 flour; assume proportional replacement
    # because supplementary recipe table not independently retrieved.
    for name, pct, k, n, gp in [
        ("C1", 0, 21.0, 0.72, 130.79),
        ("C2", 0, 46.46, 0.56, 86.52),
        ("MTP3", 3, 55.58, 0.55, 103.53),
        ("MTP6", 6, 67.79, 0.56, 142.47),
        ("MTP9", 9, 112.79, 0.48, 158.44),
        ("MTP12", 12, 128.15, 0.46, 150.66),
    ]:
        g = {"egg": 50, "sugar": 61.5, "oil": 50, "milk": 50, "baking_powder": 3.3}
        if name == "C1":
            g["wheat"] = 100
        else:
            g.update(
                {
                    "corn_starch": (100 - pct) / 2,
                    "rice": (100 - pct) / 2,
                    "milk_thistle": pct,
                }
            )
        add(
            "thistle",
            name,
            "C1" if name == "C1" else "C2",
            g,
            Process(
                duration_s=1800,
                mixing_s=360,
                mass_g=50,
                pour_ml=None,
                pan_area_cm2=pi * 2.75**2,
            ),
            Boundary(oven=True, air_C=180),
            BatterAssays(K_Pa_sn=k, n=n, Gp_Pa=gp),
        )
    # LW18 60 g exact, measured cup geometry; 50/50 blend as one ingredient
    # (the independent DSC and RVA were measured on this blend).
    for name, *_ in BLENDS:
        g = {
            "legume_" + name: 200,
            "butter": 100,
            "sugar": 120,
            "egg": 120,
            "milk": 100,
            "baking_powder": 13,
            "salt": 2,
        }
        add(
            "legume",
            name,
            "Con",
            g,
            Process(
                duration_s=1500,
                mixing_s=540,
                mass_g=60,
                pour_ml=None,
                pan_area_cm2=pi * 2.75**2,
            ),
            Boundary(oven=True, air_C=170),
        )
    # FOS25 Table 2 and method; internal chemistry of soda not measured:
    # include 1 g baking powder plus 1 g soda, assume limited acid from milk.
    # 0.12g CO2/g BP, half of 0.524g/g soda yield from acid-availability prior.
    for name, g in [
        ("Control", {"wheat": 60, "sugar": 22}),
        (
            "FOS60",
            {
                "finger_millet": 34.03,
                "amaranth": 16.24,
                "wheat": 9.72,
                "sugar": 8.8,
                "fos": 13.2,
            },
        ),
    ]:
        g.update({"skim_milk_powder": 15, "baking_powder": 2, "salt": 1, "milk": 123.6})
        add(
            "millet",
            name,
            "Control",
            g,
            Process(
                duration_s=180,
                mixing_s=60,
                mass_g=50,
                pour_ml=None,
                co2_yield_g_per_g=(0.12 + 0.262) / 2,
            ),
            Boundary(plate_C=190),
            flip_s=90,
        )
    return cases, bounds, extras, assays, controls
