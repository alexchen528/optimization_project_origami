"""Evaluation-order search trace; collision-screened selections stay separate."""

import matplotlib.pyplot as plt
import numpy as np


def save_search_trace(report, path):
    runs = report["random_trials"]
    curves = np.array([[e["best_numerically_feasible_area"] for e in r["search"]["trace"]]
                       for r in runs], dtype=float)
    x = np.arange(1, report["budget_per_run"] + 1)
    median = np.median(curves, axis=0)
    low, high = curves.min(axis=0), curves.max(axis=0)
    q25, q75 = np.quantile(curves, [0.25, 0.75], axis=0)
    fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
    ax.fill_between(x, low, high, color="#dd8b32", alpha=0.15, label="Random search min–max (20 trials)")
    ax.fill_between(x, q25, q75, color="#dd8b32", alpha=0.3, label="Random search 25–75%")
    ax.plot(x, median, color="#c57823", linewidth=3, label="Random search median")
    ax.plot(x, [e["best_numerically_feasible_area"] for e in report["slsqp"]["search"]["trace"]],
            color="#22688c", linewidth=2, label="SLSQP (one solve)")
    ax.axhline(report["summary"]["optimized_uniform_folded_footprint"], color="#555555",
               linestyle="--", linewidth=1.4, label="Optimized uniform baseline")
    if np.all(low == high) and np.all(median == report["summary"]["optimized_uniform_folded_footprint"]):
        ax.text(0.98, 0.6, "Random median and spread coincide\nwith the uniform baseline",
                transform=ax.transAxes, ha="right", fontsize=9, color="#79521c")
    ax.set_xlim(1, report["budget_per_run"])
    ax.set_xlabel("Distinct geometry evaluations (starting design counts as 1)")
    ax.set_ylabel("Best numerically feasible folded area (area units)")
    ax.set_title("Search trace | material cap 16 | seeds 0–19\n"
                 "Collision-screened final results are reported separately")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=9)
    fig.savefig(path, dpi=180)
    plt.close(fig)
