"""Fresh recipe records and separately supplied pre-bake assay measurements."""

from math import pi

from .closures_v6 import BatterAssays
from .formulations import Case
from .formulations_v5 import CATALOG_V5
from .mechanics import Material, Process
from .thermal_v4 import Boundary

CATALOG_V6 = CATALOG_V5.copy()
CATALOG_V6.update(
    {
        "cpi_commercial": Material(
            "plant",
            0.05,
            0.8357,
            0.02,
            0,
            0.01,
            source="S25 protein; residual composition prior",
        ),
        "cpi_lab": Material(
            "plant",
            0.05,
            0.8526,
            0.02,
            0,
            0.01,
            source="S25 protein; residual composition prior",
        ),
        "cpi_plasma": Material(
            "plant",
            0.05,
            0.8197,
            0.02,
            0,
            0.01,
            source="S25 protein; residual composition prior; no independent plasma functionality assay",
        ),
        "cmc": Material(
            "other",
            0.08,
            0,
            0,
            0,
            0.90,
            source="composition prior; no measured rheology closure",
        ),
        "egg_white_powder": Material(
            "egg",
            0.05,
            0.82,
            0.005,
            0,
            0,
            source="generic egg white powder composition prior",
            foam=165.0,
        ),
        "whole_egg_powder": Material(
            "egg",
            0.04,
            0.47,
            0.40,
            0,
            0,
            source="generic dried whole egg composition prior",
        ),
        "black_rice": Material(
            "flour",
            0.12,
            0.085,
            0.03,
            0.67,
            0.05,
            source="generic wholegrain black rice prior; study did not report proximate assay",
        ),
        "skim_milk_powder": Material(
            "milk", 0.04, 0.35, 0.01, 0, 0, source="composition prior"
        ),
        "tapioca_modified": Material(
            "flour",
            0.12,
            0,
            0,
            0.87,
            0,
            source="acetylated tapioca starch composition prior",
        ),
    }
)
for name, protein in (
    ("normal_spb", 0.078),
    ("normal_mpb", 0.101),
    ("waxy_spb", 0.0858),
    ("heterowaxy_mpb", 0.106),
):
    CATALOG_V6["sorghum_" + name] = Material(
        "flour",
        0.12,
        0.88 * protein,
        0.025,
        0.75,
        0.01,
        source="TAMU thesis dry basis measured protein, moisture and other fractions assumed",
    )


def inputs():
    cases, bounds, extras, assays, controls = {}, {}, {}, {}, {}

    def add(
        study, name, family, pct, g, process, boundary, control, assay=None, **extra
    ):
        key = study + ":" + name
        cases[key] = Case(study, name, family, pct, g, process)
        bounds[key] = boundary
        extras[key] = extra
        assays[key] = assay
        controls[key] = study + ":" + control

    # S25: exact Table 1 flour and isolate shares. 60 g, 180 C, 30 min.
    # Pan not reported; 60 mm circular equivalent diameter assumed.
    for name, family, weight, k, n in [
        ("NP", "control", 0, 16.28, 0.67),
        ("CCPI5", "commercial", 6, 34.85, 0.69),
        ("CCPI10", "commercial", 12, 82.48, 0.69),
        ("CCPI15", "commercial", 18, 295.27, 0.64),
        ("LCPI5", "lab", 5.9, 18.11, 0.67),
        ("LCPI10", "lab", 11.8, 19.92, 0.63),
        ("LCPI15", "lab", 17.7, 31.43, 0.54),
        ("CPLCPI5", "plasma", 6.1, 24.88, 0.57),
        ("CPLCPI10", "plasma", 12.2, 28.93, 0.48),
        ("CPLCPI15", "plasma", 18.3, 35.13, 0.65),
    ]:
        g = {
            "rice": 100 - weight,
            "water": 110,
            "sugar": 75,
            "oil": 46,
            "baking_powder": 7,
            "salt": 1.5,
            "cmc": 1,
        }
        if weight:
            g["cpi_" + family] = weight
        # Acid limited (4 g bicarbonate, 3 g citric acid), mixed wet at least 4 min.
        yield_co2 = min(4 / 84.0066, 3 * 3 / 192.124) * 44.01 / 7
        add(
            "chickpea",
            name,
            family,
            weight,
            g,
            Process(
                duration_s=1800,
                mixing_s=420,
                pour_ml=None,
                mass_g=60,
                pan_area_cm2=pi * 3**2,
                co2_yield_g_per_g=yield_co2,
            ),
            Boundary(air_C=180, oven=True),
            "NP",
            BatterAssays(K_Pa_sn=k, n=n),
            cold_reaction_fraction=0.70,
        )
    # A23: equal parts flour, egg, oil, sugar; converted egg powders.
    # 0.6% each vanilla and baking powder, 50 g batter. Cup diameter assumed 55 mm.
    for name, eggs, density, control in [
        ("WL", {"liquid_egg_white": 100}, 1.05, "WL"),
        ("WP", {"egg_white_powder": 12, "water": 88}, 1.16, "WL"),
        ("EL", {"egg": 100}, 1.29, "EL"),
        ("EP", {"whole_egg_powder": 25, "water": 75}, 1.24, "EL"),
    ]:
        g = {"wheat": 100, "oil": 100, "sugar": 102.4, "baking_powder": 2.4, **eggs}
        add(
            "egg",
            name,
            "control" if name == control else "powder",
            0 if name == control else 100,
            g,
            Process(
                duration_s=1200,
                mixing_s=600,
                mass_g=50,
                pour_ml=None,
                pan_area_cm2=pi * 2.75**2,
            ),
            Boundary(air_C=200, oven=True),
            control,
            BatterAssays(density_g_ml=density),
        )
    # OA26: no pan diameter reported; 50 mm equivalent assumed for 35 g portion.
    for pct, density in [(0, 1.09), (25, 1.07), (50, 1.05), (75, 1.04), (100, 1.03)]:
        name = "Control" if not pct else "BRF" + str(pct)
        g = {
            "rice": 100 - pct,
            "black_rice": pct,
            "sugar": 40,
            "egg": 60,
            "margarine": 50,
            "water": 35,
            "skim_milk_powder": 7.5,
            "baking_powder": 3,
            "xanthan": 1,
            "salt": 0.5,
        }
        add(
            "blackrice",
            name,
            "control" if not pct else "blackrice",
            pct,
            g,
            Process(
                duration_s=1200,
                mixing_s=360,
                pour_ml=None,
                mass_g=35,
                pan_area_cm2=pi * 2.5**2,
            ),
            Boundary(air_C=200, oven=True),
            "Control",
            BatterAssays(density_g_ml=density),
        )
    for name, control in [
        ("normal_spb", "normal_spb"),
        ("normal_mpb", "normal_spb"),
        ("waxy_spb", "waxy_spb"),
        ("heterowaxy_mpb", "waxy_spb"),
    ]:
        g = {
            "sorghum_" + name: 200,
            "tapioca_modified": 26.7,
            "sugar": 19.4 + 6.3,
            "baking_powder": 8.5,
            "salt": 3,
            "xanthan": 0.13,
            "oil": 12.6,
            "water": 360,
        }
        add(
            "sorghum",
            name,
            "control" if name == control else "mpb",
            0 if name == control else 100,
            g,
            Process(duration_s=300, mixing_s=60, mass_g=45, pour_ml=None),
            Boundary(plate_C=204),
            control,
            flip_s=150,
        )
    return cases, bounds, extras, assays, controls
