"""Draw the two audited 4×4 finalists flat at a common physical scale."""

import argparse
from collections import Counter
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
import numpy as np

from folding_demo.adapter import MiuraDemo
from folding_demo.config import UniformMiuraConfig
from folding_demo.geometry import TOLERANCE
from folding_demo.output_paths import protect_inputs

SUMMARY = Path("outputs/final_baseline_audit/summary.csv")
OUTPUT = SUMMARY.with_name("flat_crease_comparison.png")
FAMILIES = ("uniform", "nonuniform")


def load_designs(summary):
    with summary.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle) if row["case"] == "window_tight"]
    for family in FAMILIES:
        matches = [row for row in rows if row["family"] == family]
        if len(matches) != 1 or matches[0]["verification_status"] != "verified":
            raise ValueError(f"Expected exactly one verified window_tight design for {family}")
        row = matches[0]
        yield MiuraDemo(*(float(row[k]) for k in ("a", "b", "alpha_rad", "delta_rad")))


def mesh_edges(faces):
    counts = Counter(tuple(sorted((i, j))) for face in faces
                     for i, j in zip(face, np.roll(face, -1)))
    boundary = [edge for edge, count in counts.items() if count == 1]
    creases = [edge for edge, count in counts.items() if count == 2]
    return boundary, creases


def draw_comparison(summary, output):
    protect_inputs(output.parent, (output.name,), (summary,))
    designs = list(load_designs(summary))
    cm = UniformMiuraConfig().centimeters_per_unit
    sheets = []
    for model in designs:
        flat = model.fold(0.)
        if np.max(np.abs(flat[:, 2])) > TOLERANCE:
            raise ValueError("The sheet at gamma=0 must lie in the anchor XY plane")
        xy = flat[:, :2] * cm
        # Retain the anchor orientation and center each bounding box by translation.
        sheets.append(xy - (xy.min(axis=0) + xy.max(axis=0)) / 2)

    half_width, half_height = np.max([np.ptp(xy, axis=0) / 2 for xy in sheets], axis=0)
    offset = half_width + 5
    x_limit = offset + half_width + 5
    bottom, top = -half_height - 13, half_height + 9
    figure_width = 10.8
    fig = plt.figure(figsize=(figure_width, figure_width * (top - bottom) / (2 * x_limit)),
                     facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(-x_limit, x_limit), ylim=(bottom, top), aspect="equal")
    ax.set_axis_off()

    titles = ("Uniform Miura · δ = 0°",
              f"Nonuniform Miura · δ = {np.rad2deg(designs[1].delta):+.2f}°")
    for model, sheet, center, title in zip(designs, sheets, (-offset, offset), titles):
        xy = sheet + [center, 0]
        boundary, creases = mesh_edges(model.faces)
        ax.add_collection(PolyCollection(xy[model.faces], facecolors="#f8f5ed", edgecolors="none"))
        ax.add_collection(LineCollection(xy[creases], colors="#41444a", linewidths=.85, capstyle="round"))
        ax.add_collection(LineCollection(xy[boundary], colors="#202329", linewidths=1.65, capstyle="round"))
        ax.text(center, half_height + 4.6, title, ha="center", va="center",
                fontsize=16, fontweight="bold", color="#202329")

    bar_y = -half_height - 5.6
    ax.plot([-5, 5], [bar_y, bar_y], color="#202329", lw=1.5, solid_capstyle="butt")
    ax.vlines([-5, 5], bar_y - .65, bar_y + .65, color="#202329", lw=1.5)
    ax.text(0, bar_y - 2.1, "10 cm", ha="center", va="top", fontsize=10, color="#202329")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=300, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=SUMMARY)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    draw_comparison(args.summary, args.output)
    print(args.output)


if __name__ == "__main__":
    main()
