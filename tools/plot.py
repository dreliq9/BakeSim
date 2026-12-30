"""Render held-out endpoint predictions from the committed benchmark CSV."""

import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np


def main():
    with open("results/predictions.csv") as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if r["split"] == "loo" and r["seconds"] == "240"
        ]
    names = sorted(
        {r["held_out"] for r in rows},
        key=lambda n: next(
            float(r["actual_loss_pct"]) for r in rows if r["held_out"] == n
        ),
    )

    def values(method, key):
        series = {r["held_out"]: float(r[key]) for r in rows if r["method"] == method}
        return [series[n] for n in names]

    mpl.rcParams.update(
        {
            "svg.hashsalt": "bakesim",
            "font.size": 11,
            "text.color": "#183246",
            "ytick.color": "#183246",
            "xtick.color": "#436071",
        }
    )
    fig, ax = plt.subplots(figsize=(10, 5.25))
    fig.subplots_adjust(top=0.72, left=0.13, right=0.96, bottom=0.18)
    fig.text(0.065, 0.905, "Where the simulator missed", fontsize=21, weight="bold")
    fig.text(
        0.065,
        0.84,
        "Mass lost after 240 seconds  •  % of poured mass  •  each flour held out in turn",
        fontsize=12,
    )
    y = np.arange(len(names))
    for offset, key, label, color, mark in [
        (0, "mean", "Observed", "#152f45", "o"),
        (0.16, "recipe_physics", "Recipe alone", "#cd4d21", "D"),
        (-0.16, "viscosity_physics", "With measured viscosity", "#008578", "s"),
    ]:
        val = values(key, "actual_loss_pct" if key == "mean" else "pred_loss_pct")
        ax.scatter(
            val, y + offset, s=57, color=color, label=label, marker=mark, zorder=3
        )
    ax.set_yticks(y, [n.title() for n in names])
    ax.set_xticks(range(8, 25, 2))
    ax.set_xlim(8, 24)
    ax.set_ylim(6.6, -0.6)
    ax.tick_params(length=0, pad=9)
    ax.grid(axis="x", color="#dde6eb")
    for pos in np.arange(0.5, 6):
        ax.axhline(pos, color="#e7edf1", lw=0.8)
    ax.spines[:].set_visible(False)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(-0.02, 0.995),
        ncol=3,
        frameon=False,
        borderaxespad=0,
    )
    fig.text(
        0.065,
        0.035,
        "Observations digitized from Lorente-Bailo et al. (2021), Fig. 7, with published rice and oat endpoints.",
        fontsize=9,
    )
    path = Path("results") / "holdouts.svg"
    fig.savefig(path, metadata={"Date": None})
    path.write_text(
        "".join(line.rstrip() + "\n" for line in path.read_text().splitlines())
    )


if __name__ == "__main__":
    main()
