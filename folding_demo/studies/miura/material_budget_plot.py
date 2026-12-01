"""Full-range and tight-cap views of independently screened sweep winners."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def save_sweep_plot(report, path):
    results = report["results"]
    caps = np.array(report["material_caps"])
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), sharey=True, layout="constrained")
    for family, color in (("uniform", "#267087"), ("nonuniform", "#c66e2e")):
        winners = [r["families"][family]["winner"] for r in results]
        areas = [w["folded_footprint"] if w else np.nan for w in winners]
        for ax in axes:
            ax.plot(caps, areas, color=color, linewidth=1.8, label=family.capitalize())
            for cap, area, winner in zip(caps, areas, winners):
                if winner:
                    ax.plot(cap, area, "o", color=color, markersize=7,
                            markerfacecolor=color if winner["cap_binding_within_tolerance"] else "white")
                else:
                    ax.text(cap, 0.05, f"Missing {family}", transform=ax.get_xaxis_transform(),
                            rotation=90, color=color, fontsize=8)
    comparison = report["benchmark_comparison"]
    ref = comparison["benchmark_nonuniform_selected"]
    if ref:
        axes[0].scatter([16], [ref["folded_footprint"]], marker="x", color="#333333", s=60,
                        zorder=5, label="Cap-16 benchmark (single start)")
    axes[0].set_title("All five material caps")
    axes[1].set_title("Tight caps (zoom)")
    axes[1].set_xlim(caps[0] - 0.06, caps[3] + 0.06)
    axes[1].set_xticks(caps[:4], [f"{caps[0]:.6f}\n(seed area)", "10.75", "11.00", "11.50"])
    axes[1].tick_params(axis="x", labelsize=9)
    for ax in axes:
        ax.set_xlabel("Material-area cap (area units)")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("Best screened folded footprint (area units)")
    axes[0].legend(loc="best", fontsize=9)
    axes[1].legend(handles=[Line2D([], [], marker="o", color="#555555", linestyle="none", label="Cap active within tolerance"),
                            Line2D([], [], marker="o", color="#555555", markerfacecolor="white", linestyle="none", label="Cap has slack")],
                   loc="best", fontsize=8)
    fig.suptitle("Material-budget sweep | five fixed paired starts per family and cap\n"
                 "Winners pass fresh geometry, path validation and the 361-state zero-thickness collision screen", fontsize=12)
    fig.savefig(path, dpi=180)
    plt.close(fig)
