"""Extract experimental vector paths from the identified author manuscript."""

import csv
import hashlib
import sys

import fitz
import numpy as np

SHA = "3c5a1315058093eefb582c0bb56e9d76c579ddec0df7f193b7ca70daafda7d20"
COLORS = {
    (0, 0, 1): 180,
    (0, 0.498, 0): 200,
    (1, 0, 0): 220,
    (0, 0.749, 0.749): 240,
    (0.749, 0, 0.749): 260,
}
TIMES = np.arange(30, 241, 30)


def extract(path):
    with open(path, "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != SHA:
            raise ValueError("Unexpected PDF edition")
    doc = fitz.open(path)
    curves = {}
    for page in (13, 14):
        for d in doc[page].get_drawings():
            if len(d["items"]) != 66:
                continue
            temp = COLORS[tuple(round(x, 3) for x in d["color"])]
            xy = np.array([tuple(d["items"][0][1])] + [tuple(i[2]) for i in d["items"]])
            t = (xy[:, 0] - xy[0, 0]) * 240 / (xy[-1, 0] - xy[0, 0])
            if page == 13:
                tag = "disk" if d["dashes"] == "[] 0" else "upper"
                values = 250 * (590.0275269 - xy[:, 1]) / (590.0275269 - 427.9116516)
            else:
                tag = "loss"
                values = 25 * (xy[:, 1] - 174.1016998) / (335.7905884 - 174.1016998)
            curves[temp, tag] = np.interp(TIMES, t, values)
    return [
        (k, int(t), *[round(curves[k, v][i], 4) for v in ("disk", "upper", "loss")])
        for k in sorted(COLORS.values())
        for i, t in enumerate(TIMES)
    ]


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(["plate_C", "seconds", "disk_C", "upper_C", "loss_pct"])
    w.writerows(extract(sys.argv[1]))
