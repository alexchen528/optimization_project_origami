"""Figures for the two saved designs' near-closure replay."""

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np

COLORS = {"uniform": "#175a89", "nonuniform": "#9c4026"}
LABELS = {"uniform": "Uniform", "nonuniform": "One adjustment"}


def plot_height(runs, output):
    fig, ax = plt.subplots(figsize=(8, 4.4), layout="constrained")
    ax.axvspan(177, 180, color="#e8edf1", zorder=0)
    ax.axhline(4, color="#43505e", linestyle="--", linewidth=1.25, label="4 cm allowance")
    for diagnostics, rows, *_ in runs:
        family = diagnostics["summary"]["family"]
        color = COLORS[family]
        ax.plot([r["gamma_deg"] for r in rows], [r["height_cm"] for r in rows],
                lw=2.4, color=color, label=LABELS[family])
        for crossing in diagnostics["height_crossings"]:
            x = crossing["state"]["gamma_deg"]
            ax.scatter(x, 4, color=color, edgecolor="white", linewidth=1, s=52, zorder=4)
            offset = (0, -19) if family == "uniform" else (12, 12)
            ax.annotate(f"{x:.2f}°", (x, 4), xytext=offset, textcoords="offset points",
                        color=color, fontweight="bold", ha="center", va="center")
    ax.set(xlim=(170, 180), ylim=(0, None), xticks=np.arange(170, 181),
           xlabel="Engine activation γ (degrees)", ylabel="Package height (cm)")
    ax.set_title("Package height approaching full closure", loc="left", fontweight="bold")
    ax.grid(axis="y", alpha=.22)
    ax.legend(frameon=False)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def plot_creases(runs, output, centimeters_per_unit):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), sharex=True, sharey=True, layout="constrained")
    for ax, (diagnostics, _, _, model, creases) in zip(axes, runs):
        summary = diagnostics["summary"]
        family = summary["family"]
        flat = model.flat_vertices[:, :2] * centimeters_per_unit
        faces = model.faces
        boundaries = flat[np.column_stack([faces, faces[:, 0]])]
        ax.add_collection(LineCollection(boundaries, colors="#a9b4c0", lw=1.05))
        lagging = set(summary["least_closed_crease_ids_at_177"].split())
        for category, color, lw, style in (
                (lagging, COLORS[family], 3.1, "solid"),
                ({summary["input_crease_id"]}, "#272a42", 2.1, "dashed")):
            segments = [flat[list(c.vertices)] for c in creases if c.id in category]
            ax.add_collection(LineCollection(segments, colors=color, lw=lw, linestyles=style))
        for i, (x, y) in enumerate(flat):
            ax.annotate(str(i), (x, y), xytext=(1, 3), textcoords="offset points",
                        fontsize=6.7, color="#3a4655")
        ax.autoscale()
        ax.margins(.095)
        ax.set_aspect("equal")
        ax.set_title(f"{LABELS[family]} · {len(lagging)} tied at {summary['max_residual_at_177_deg']:.2f}°",
                     fontsize=11)
        ax.set_xlabel("Anchor x (cm)")
    axes[0].set_ylabel("Anchor y (cm)")
    fig.suptitle("Least-closed creases at γ = 177°", fontweight="bold")
    input_crease = runs[0][0]["summary"]["input_crease_id"].replace("-", "–")
    legend = [
        Line2D([0], [0], color=COLORS["uniform"], lw=3, label="Uniform lag set"),
        Line2D([0], [0], color=COLORS["nonuniform"], lw=3, label="One-adjustment lag set"),
        Line2D([0], [0], color="#272a42", lw=2, linestyle="--", label=f"Engine input ({input_crease})"),
    ]
    axes[0].legend(handles=legend, frameon=False, fontsize=8, loc="upper left")
    fig.savefig(output, dpi=180)
    plt.close(fig)
