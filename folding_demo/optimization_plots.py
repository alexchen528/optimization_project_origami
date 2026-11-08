"""Small, honest iteration and geometry figures for the optimization report."""

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np


def save_convergence(report, path):
    history = report["history"]
    iterations = [r["iteration"] for r in history]
    area = [r["folded_footprint"] if r["geometry_valid"] else np.nan for r in history]
    violation = [r["max_normalized_violation"] for r in history]
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True, layout="constrained")
    axes[0].plot(iterations, area, "o-", color="#287f8e", label="Initial + actual callback iterates")
    axes[0].set_ylabel("Folded footprint (area units)")
    axes[0].legend(fontsize=9)
    axes[1].plot(iterations, violation, "o-", color="#b44b35")
    axes[1].axhline(report["configuration"]["feasibility_tolerance"], ls="--", color="#666666",
                    label="Independent feasibility tolerance")
    axes[1].set_yscale("symlog", linthresh=1e-9)
    axes[1].set_ylim(0, max(max(violation) * 2, report["configuration"]["feasibility_tolerance"] * 10))
    axes[1].set_ylabel("Max normalized violation\n(inequalities and bounds)")
    axes[1].set_xlabel("Callback index (0 = initial point)")
    axes[1].legend(fontsize=9)
    for ax in axes:
        ax.grid(alpha=0.25)
    family = report["configuration"]["design_family"].replace("_", " ").title()
    fig.suptitle(f"{family} SLSQP | true iterates, including infeasible points")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def save_comparison(designs, report, path):
    fig = plt.figure(figsize=(11, 8), facecolor="white")
    vertices = np.concatenate([d[state] for d in designs.values() for state in ("deployed", "folded")])
    low, high = vertices.min(axis=0), vertices.max(axis=0)
    center, radius = (low + high) / 2, 0.55 * np.max(high - low)
    # Both columns use the same x/y scale; deployed views also share the z scale.
    for row, (name, design) in enumerate(designs.items()):
        faces = design["faces"]
        colors = ["#287f8e" if i % 2 else "#75bdba" for i in range(len(faces))]
        for column, state in enumerate(("deployed", "folded")):
            v = design[state]
            width, length = np.ptp(v[:, :2], axis=0)
            index = row * 2 + column + 1
            if state == "deployed":
                ax = fig.add_subplot(len(designs), 2, index, projection="3d", proj_type="ortho")
                ax.add_collection3d(Poly3DCollection(v[faces], facecolors=colors,
                                                     edgecolors="#173b49", linewidths=0.7))
                for setter, mid in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), center):
                    setter(mid - radius, mid + radius)
                ax.set_box_aspect((1, 1, 1))
                ax.view_init(elev=38, azim=-60)
                ax.set_zlabel("z")
            else:
                ax = fig.add_subplot(len(designs), 2, index)
                ax.add_collection(PolyCollection(v[faces, :2], facecolors=colors,
                                                 edgecolors="#173b49", linewidths=0.7))
                ax.add_patch(Rectangle(v[:, :2].min(axis=0), width, length,
                                       fill=False, edgecolor="#b44b35", linestyle="--"))
                ax.set_xlim(center[0] - radius, center[0] + radius)
                ax.set_ylim(center[1] - radius, center[1] + radius)
                ax.set_aspect("equal", adjustable="box")
                ax.grid(alpha=0.15)
            ax.set_xlabel("x (length units)")
            ax.set_ylabel("y (length units)")
            ax.tick_params(labelsize=8)
            gamma = r"\pi/2" if state == "deployed" else r"\pi"
            ax.set_title(f"{name.capitalize()} {state} | $\\gamma={gamma}$\n"
                         f"Rectangle {width:.3f} x {length:.3f} = {width * length:.3f}", fontsize=11)
    improvement = report["objective_improvement_fraction"]
    fig.suptitle("Uniform Miura | initial and selected feasible designs" +
                 (f" | {100 * improvement:.1f}% reduction" if improvement is not None else ""), fontsize=14)
    fig.text(0.5, 0.02, "Same scale and frame rule. 1 unit = 10 cm. Collision status: not screened.\n"
             "Folded panels overlap at the exact zero-thickness endpoint; layer ordering is unverified.",
             ha="center", fontsize=9)
    fig.subplots_adjust(top=0.85, bottom=0.12, left=0.06, right=0.96, hspace=0.42, wspace=0.28)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def save_crease_comparison(designs, report, path):
    """Columns compare uniform/nonuniform designs; rows show flat/folded geometry."""
    fig, axes = plt.subplots(2, len(designs), figsize=(11, 8), squeeze=False)
    for row, state in enumerate(("flat", "folded")):
        combined = np.concatenate([d[state][:, :2] for d in designs.values()])
        low, high = combined.min(axis=0), combined.max(axis=0)
        center, radius = (low + high) / 2, 0.55 * np.max(high - low)
        for column, (name, design) in enumerate(designs.items()):
            ax = axes[row, column]
            v, faces = design[state], design["faces"]
            colors = ["#287f8e" if i % 2 else "#75bdba" for i in range(len(faces))]
            ax.add_collection(PolyCollection(v[faces, :2], facecolors=colors,
                                             edgecolors="#173b49", linewidths=0.8))
            ax.set_xlim(center[0] - radius, center[0] + radius)
            ax.set_ylim(center[1] - radius, center[1] + radius)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlabel("x (length units)")
            ax.set_ylabel("y (length units)")
            ax.grid(alpha=0.15)
            e = report["initial_design"] if name == "initial" else report["selected_feasible_candidate"]
            label = "Optimized uniform baseline" if name == "initial" else "Selected nonuniform design"
            if state == "flat":
                p, m = e["parameters"], e["measurements"]
                ax.set_title(f"{label} | flat crease pattern\n"
                             f"Material {m['material_area']:.6f}; delta {p['delta_degrees']:.3f} degrees")
            else:
                width, length = np.ptp(v[:, :2], axis=0)
                ax.add_patch(Rectangle(v[:, :2].min(axis=0), width, length,
                                       fill=False, edgecolor="#b44b35", linestyle="--"))
                ax.set_title(f"Exact folded endpoint | gamma = pi\n"
                             f"Rectangle {width:.6f} x {length:.6f} = {width * length:.6f}")
    fig.suptitle("One boundary-angle adjustment | optimized uniform vs nonuniform Miura", fontsize=14)
    fig.text(0.5, 0.025, "Same anchor-frame rule; shared scale within each row. 1 length unit = 10 cm.\n"
             "Collision status: not screened. Endpoint stacking does not establish layer ordering.",
             ha="center", fontsize=9)
    fig.subplots_adjust(top=0.87, bottom=0.12, left=0.08, right=0.96, hspace=0.4, wspace=0.25)
    fig.savefig(path, dpi=180)
    plt.close(fig)
