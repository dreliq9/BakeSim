"""Published, assay-specific ingredient records plus explicit proxy composition."""

import csv
from dataclasses import replace

import numpy as np

from .materials import ROOT
from .mechanics import CATALOG, Material


def rows(filename):
    with (ROOT / filename).open() as f:
        return list(csv.DictReader(f))


FLOUR_ASSAYS = {r["cultivar"]: r for r in rows("flour_assays_v4.csv")}
PEA_ASSAYS = {r["lot"]: r for r in rows("pea_assays_v4.csv")}


def catalog():
    result = CATALOG.copy()
    for name, r in FLOUR_ASSAYS.items():

        def n(key, r=r):
            return float(r[key])

        # Protein basis not explicitly stated in Table 1. Treat as reported
        # at recipe's 14%-moisture basis; dry-basis alternative untested.
        w, p, f, fiber, ash = (
            0.14,
            n("protein_pct") / 100,
            0.014,
            0.024,
            n("ash_pct") / 100,
        )
        result["cho_" + name] = Material(
            "wheat",
            w,
            p,
            f,
            0.9 * (1 - w - p - f - fiber - ash),
            fiber,
            source="C19 Tables 1–2",
            assumed=(
                "fat/fiber proxy",
                "starch by difference",
                "protein basis assumed",
            ),
            dry_gluten=n("dry_gluten_pct") / 100,
            water_src_pct=n("water_src_pct"),
            sds_ml=n("sds_ml"),
            mix_time_min=n("mix_time_min"),
            amylose_pct=n("amylose_pct"),
            rva_peak_rvu=n("rva_peak_rvu"),
            rva_hold_rvu=n("rva_hold_rvu"),
            rva_final_rvu=n("rva_final_rvu"),
            damaged_starch_pct=n("damaged_starch_pct"),
        )
    result["pea_study_wheat"] = replace(
        CATALOG["wheat"],
        water=0.11,
        protein=0.09,
        starch=0.9 * (1 - 0.11 - 0.09 - 0.014 - 0.024 - 0.0055),
        source="P20 cake flour, assumed composition",
        assumed=(
            "cake flour protein prior",
            "11% recipe moisture basis",
            "starch/fat/fiber priors",
        ),
    )
    # Three explicitly distinct milling conditions. Their measured WAC, foaming
    # and minimum gel concentration are not asserted to be the P20 flour's own.
    for name, r in PEA_ASSAYS.items():
        result["eze_" + name] = Material(
            "flour",
            0.11,
            0.24,
            0.02,
            0.48,
            0.10,
            source="E24 Tables 1–2, other-lot proxy",
            assumed=("proximate prior", "starch prior", "different milling lot"),
            flour_wac=float(r["wac_g_g"]),
            flour_foam=float(r["foam_capacity_pct"]),
            flour_mgc=float(r["least_gelation_flour_pct"]),
        )
    yellow = [result["eze_" + k] for k in PEA_ASSAYS if k.startswith("yellow")]
    result["pea_study_yellow"] = replace(
        yellow[0],
        source="E24 mean of three yellow-flour milling conditions; P20 proxy",
        flour_wac=float(np.mean([m.flour_wac for m in yellow])),
        flour_foam=float(np.mean([m.flour_foam for m in yellow])),
        flour_mgc=float(np.mean([m.flour_mgc for m in yellow])),
    )
    return result


CATALOG_V4 = catalog()
