"""Extract only no-reductant bars (control and 1,2,5,10,20%) from thesis.

Requires legally obtained PDF and PyMuPDF. The plot's blue shapes are vector
rectangles, so linear axis calibration does not depend on raster resolution.
"""

import csv
import sys

import fitz


def bars(page, axis_max, top, bottom):
    rectangles = []
    for drawing in page.get_drawings():
        color = drawing["fill"]
        if (
            color is not None
            and abs(color[0] - 0.267) < 0.01
            and abs(color[2] - 0.769) < 0.01
        ):
            rectangles.extend(item[1] for item in drawing["items"] if item[0] == "re")
    rectangles.sort(key=lambda r: r.x0)
    if len(rectangles) != 16:
        raise ValueError("Expected 16 bars")
    return [axis_max * (bottom - r.y0) / (bottom - top) for r in rectangles]


def main():
    doc = fitz.open(sys.argv[1])
    # Printed pages 41–45; PDF pages 54–58 (1-based); y positions in PDF points.
    series = [
        bars(doc[53], 300, 265.68, 363.52),
        bars(doc[54], 7, 109.09, 221.06),
        bars(doc[55], 14, 199.07, 299.76),
        bars(doc[56], 2.5, 164.29, 263.36),
        bars(doc[57], 4000, 109.09, 200.43),
    ]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "replacement_pct",
            "water_g",
            "stack_mass_g",
            "stack_height_mm",
            "diameter_mm",
            "specific_volume_ml_g",
            "hardness_gf",
        ]
    )
    for i, level, water in zip(
        [0, 11, 12, 13, 14, 15],
        [0, 1, 2, 5, 10, 20],
        [230, 230.7, 232.1, 234.3, 236.2, 236.1],
        strict=True,
    ):
        mass, height, diameter, volume, hardness = [s[i] for s in series]
        writer.writerow(
            [
                level,
                water,
                round(mass, 1),
                round(height * 10, 1),
                round(diameter * 10, 1),
                round(volume, 2),
                round(hardness),
            ]
        )


if __name__ == "__main__":
    main()
