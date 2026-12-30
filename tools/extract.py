"""Rebuild the approximate experimental data from a user-supplied author PDF."""

import csv
import sys
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import fitz
import numpy as np
from PIL import Image

SHA = "887b4d378f9152789cbc88493dce3bf23a817238a93ec585215e19db4fea801c"
FLOURS = ["wheat", "spelt", "rice", "oats", "lentil", "corn", "chickpea"]


def read_panel(document, panel, temperature):
    png = document.extract_image(panel["xref"])["image"]
    pixels = np.array(Image.open(BytesIO(png)).convert("RGB"))
    if pixels.shape != (840, 1120, 3):
        raise ValueError("Unexpected axes")
    red = (pixels[:, :, 0] > 200) & (pixels[:, :, 1] < 60) & (pixels[:, :, 2] < 60)
    red[80:162, 160:560] = False  # legend
    # Red strokes are experimental means. Blue solver traces never enter scoring.
    for t in range(30, 241, 30):
        x = min(round(146 + 868 * t / 250), 978)
        ys = np.where(red[:, x])[0]
        if len(ys) == 0 or np.ptp(ys) > 15:
            raise ValueError(f"Ambiguous mean at {t}s")
        y = np.median(ys)
        yield 20 + 80 * (746 - y) / 683 if temperature else 25 * (695.4 - y) / 632.4


def extract(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != SHA:
        raise ValueError(
            "This digitizer is specific to the author manuscript. See docs/data.md"
        )
    with fitz.open(pdf) as doc:

        def panels(page):
            return sorted(
                doc[page - 1].get_image_info(xrefs=True),
                key=lambda b: (round(b["bbox"][1] / 10), b["bbox"][0]),
            )

        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(["flour", "seconds", "surface_C", "loss_pct"])
        for name, top, loss in zip(FLOURS, panels(24), panels(25), strict=True):
            series = zip(
                read_panel(doc, top, True), read_panel(doc, loss, False), strict=True
            )
            for i, (temp, mass) in enumerate(series, 1):
                if i == 8:
                    # Higher precision textual means, manuscript lines 259 and 330-331.
                    temp = {"chickpea": 89.6, "spelt": 91.6}.get(name, temp)
                    mass = {"oats": 9.71, "rice": 21.33}.get(name, mass)
                writer.writerow([name, 30 * i, f"{temp:.1f}", f"{mass:.2f}"])


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
