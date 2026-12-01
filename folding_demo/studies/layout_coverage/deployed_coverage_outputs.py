"""CSV and figures for the fixed-target coverage experiment."""

import importlib.metadata
import json
import platform

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch, Rectangle
import numpy as np

from folding_demo.adapter import MiuraDemo, UPSTREAM_COMMIT
from folding_demo.evaluate import parameters_vector
from .layout_sweep import FAMILIES
from .layout_sweep_outputs import write_csv
from folding_demo.projected_coverage import coverage_geometry
from .width_material_outputs import measurement_columns

REPRODUCTION = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
                "-n origami python -m folding_demo.deployed_coverage_study --workers 3")


def audit_rows(report):
    for row in report["audit"]:
        worst = row["dense_deployment"]["worst_coverage"]
        expected = row["expected_approximate_fraction"]
        delta = row["difference_from_scratch"]
        yield {"cap_cm2": row["cap_cm2"], "family": row["family"], "region": row["region"],
               "worst_coverage_percent": 100 * worst["value"],
               "worst_coverage_activation_degrees": worst["activation_gamma_degrees"],
               "scratch_approximate_percent": 100 * expected if expected is not None else None,
               "difference_percentage_points": 100 * delta if delta is not None else None,
               **measurement_columns(row["saved_winner"])}


def summary_rows(report):
    winners = {(c["cap_cm2"], c["required_coverage"], c["family"]): c["winner"] for c in report["cells"]}
    controls = {(r["cap_cm2"], r["family"]): r for r in report["audit"]}
    for cell in report["cells"]:
        cap, coverage, family = [cell[k] for k in ("cap_cm2", "required_coverage", "family")]
        w = cell["winner"]
        minimum = w["worst_coverage"] if w else {}
        control = controls[cap, family]
        original = control["saved_winner"]
        u, n = (winners[cap, coverage, f] for f in FAMILIES)
        compact = cell["compact"]
        trigger = cell["missed_coverage_trigger"]
        yield {"cap_cm2": cap, "required_coverage_percent": 100 * coverage, "family": family,
               "status": "verified" if w else "unresolved", "region": w["region"] if w else None,
               "worst_coverage_percent": 100 * minimum["value"] if w else None,
               "worst_coverage_activation_degrees": minimum.get("activation_gamma_degrees"),
               "signed_coverage_margin_percentage_points": 100 * minimum["signed_margin"] if w else None,
               "compact_verified": bool(compact), "compact_footprint_cm2": 100 * compact["folded_footprint"] if compact else None,
               "span_only_control_cm2": 100 * original["folded_footprint"],
               "span_only_control_coverage_percent": 100 * control["dense_deployment"]["worst_coverage"]["value"],
               "nonuniform_savings_percent": 100 * (1 - n["folded_footprint"] / u["folded_footprint"]) if u and n else None,
               "solve_rounds": len(cell["rounds"]),
               "added_activation_degrees": trigger["activation_gamma_degrees"] if trigger else None,
               **measurement_columns(w)}


def plot_coverage(report, path):
    fig, axes = plt.subplots(1, 3, figsize=(12.1, 4.6), sharey=True, layout="constrained")
    lookup = {(r["cap_cm2"], r["family"]): r for r in report["audit"]}
    for ax, cap in zip(axes, report["caps_cm2"]):
        for i, (family, color) in enumerate(zip(FAMILIES, ("#214c78", "#ad5325"))):
            rows = [r for r in report["cells"] if r["cap_cm2"] == cap and r["family"] == family]
            x = [100 * r["required_coverage"] for r in rows]
            y = [100 * r["winner"]["folded_footprint"] if r["winner"] else np.nan for r in rows]
            ax.plot(x, y, "o-", color=color, linewidth=1.6, markersize=5, label=f"{family.capitalize()} Miura")
            control = lookup[cap, family]
            ax.scatter(100 * control["dense_deployment"]["worst_coverage"]["value"],
                       100 * control["saved_winner"]["folded_footprint"],
                       marker="D", facecolors="none", edgecolors=color, s=62, zorder=4)
            for required, area in zip(x, y):
                if np.isnan(area):
                    ax.scatter(required + (i - .5) * .18, .038, transform=ax.get_xaxis_transform(),
                               color=color, marker="x", s=40)
        ax.set_title(f"{cap:,.3f} cm² cap" if cap % 1 else f"{cap:,.0f} cm² cap")
        ax.set_xticks([100 * t for t in report["coverage_thresholds"]])
        ax.set_xlim(34.6, 40.4)
        ax.set_xlabel("Required coverage (%)")
        ax.grid(axis="y", alpha=.2)
        ax.margins(y=.11)
    axes[0].set_ylabel("Verified folded footprint (cm²)")
    axes[0].legend(loc="best", fontsize=8)
    fig.suptitle("4 × 4 Miura deployed coverage · sampled activation 85°–95°", weight="bold")
    fig.supxlabel("Open diamonds show the saved span-only designs at their measured coverage. × marks an unresolved search.",
                  fontsize=9)
    fig.savefig(path, dpi=185)
    plt.close(fig)


def save_overlay(report, path):
    original, recovery = report["caps_cm2"][:2]
    audit = {(r["cap_cm2"], r["family"]): r for r in report["audit"]}
    fig, axes = plt.subplots(1, 2, figsize=(9.7, 4.7), sharex=True, sharey=True, layout="constrained")
    extents = []
    for ax, cap, name in zip(axes, (recovery, original), ("Compact design", "Bulky design")):
        row = audit[cap, "nonuniform"]
        bounds = np.array(row["dense_deployment"]["coverage_target_bounds"])
        minimum = row["dense_deployment"]["worst_coverage"]
        model = MiuraDemo(*parameters_vector(row["saved_winner"]["parameters"]))
        vertices = model.fold(minimum["activation_gamma_radians"])
        coverage, tiles = coverage_geometry(vertices, model.faces, bounds, pieces=True)
        center = bounds.mean(axis=0)
        limits = 10 * (bounds - center)
        width, height = limits[1] - limits[0]
        ax.add_patch(Rectangle(limits[0], width, height, facecolor="#f6d9c4", edgecolor="none"))
        ax.add_collection(PolyCollection([10 * (t - center) for t in tiles],
                                         facecolors="#75bba9", edgecolors="face", linewidths=.22))
        ax.add_collection(PolyCollection(10 * (vertices[model.faces, :2] - center),
                                         facecolors="none", edgecolors="#2a4554", linewidths=.42, alpha=.42))
        ax.add_patch(Rectangle(limits[0], width, height, facecolor="none", edgecolor="#203b49", lw=1.25))
        extents.extend((limits, 10 * (vertices[:, :2] - center)))
        ax.set_title(f"{name} · {100 * coverage:.2f}% covered\n"
                     f"Worst sampled activation {minimum['activation_gamma_degrees']:g}°", fontsize=11)
        ax.set_xlabel("Anchor X relative to target center (cm)")
        ax.set_aspect("equal")
    low, high = np.concatenate(extents).min(axis=0) - 1.0, np.concatenate(extents).max(axis=0) + 1.0
    axes[0].set_xlim(low[0], high[0])
    axes[0].set_ylim(low[1], high[1])
    axes[0].set_ylabel("Anchor Y relative to target center (cm)")
    fig.legend(handles=[Patch(facecolor="#75bba9", label="Covered target"),
                        Patch(facecolor="#f6d9c4", label="Target gaps"),
                        Patch(facecolor="none", edgecolor="#203b49", label="Target boundary")],
               loc="outside lower center", ncols=3, frameon=False)
    fig.suptitle("Same-size target at each saved design’s worst sampled state", weight="bold")
    fig.savefig(path, dpi=185)
    plt.close(fig)


def save_outputs(report, root):
    root.mkdir(parents=True, exist_ok=True)
    report["runtime"] = {"python": platform.python_version(), "upstream_commit": UPSTREAM_COMMIT,
                         **{p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib")}}
    (root / "reproduce.txt").write_text(REPRODUCTION + "\n", encoding="utf-8")
    with (root / "report.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    write_csv(root / "summary.csv", summary_rows(report))
    write_csv(root / "span_only_audit.csv", audit_rows(report))
    plot_coverage(report, root / "coverage_footprint.png")
    save_overlay(report, root / "target_overlay.png")
