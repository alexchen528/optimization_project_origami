"""CSV exports and figure for the layout coverage experiment."""

import importlib.metadata
import json
import platform

import matplotlib.pyplot as plt
import numpy as np

from folding_demo.adapter import UPSTREAM_COMMIT
from .layout_coverage_study import COVERAGE, MAX_COVERAGE, MIN_AREA, objective_order, recovery_bracket
from .layout_sweep_outputs import write_csv
from .width_material_outputs import measurement_columns

REPRODUCTION = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
                "-n origami python -m folding_demo.layout_coverage_study --workers 8")


def summary_rows(report):
    cells = report["grid"] + report["refinement"]
    lookup = {(tuple(c["layout"]), c["cap_cm2"], c["task"], c["family"]): c["winner"] for c in cells}
    for cell in sorted(cells, key=lambda c: (c["cap_cm2"], c["task"], c["layout"], c["family"])):
        layout, cap, task, family = (cell[k] for k in ("layout", "cap_cm2", "task", "family"))
        w = cell["winner"]
        coverage = w["worst_coverage"] if w else {}
        uniform, nonuniform = [lookup[tuple(layout), cap, task, f] for f in report["families"]]
        active_epigraph = []
        if w and task == MAX_COVERAGE:
            check = cell["rounds"][w["round"]]["checks"][w["check_id"] - 1]
            samples = check["original_evaluation"]["measurements"]["deployment_samples"]
            active_epigraph = [float(np.rad2deg(s["activation_gamma_radians"])) for s in samples
                               if abs(s["coverage"] - w["search_t"]) <= 1e-6]
        shared_peers = [c for c in report["grid"] if c["task"] == task and c["cap_cm2"] == cap and c["winner"]]
        rank = None
        if w and cell["stage"] == "shared_caps":
            rank = 1 + sum(objective_order(c["winner"], task) < objective_order(w, task) for c in shared_peers)
        yield {"panel_rows": layout[0], "panel_columns": layout[1], "family": family,
               "sheet_cap_cm2": cap, "task": task, "cap_stage": cell["stage"], "status": "verified" if w else "unresolved",
               "rank_across_layouts_and_families_at_shared_cap": rank,
               "minimum_deployed_coverage_percent": 100 * coverage["value"] if w else None,
               "worst_coverage_activation_degrees": coverage.get("activation_gamma_degrees"),
               "signed_coverage_margin_to_38_percent_pp": 100 * w["signed_coverage_margin_to_38_percent"] if w else None,
               "signed_footprint_margin_to_120_cm2": 100 * w["signed_footprint_margin_to_120_cm2"] if w else None,
               "solve_grid_t_percent": 100 * w["search_t"] if w and task == MAX_COVERAGE else None,
               "signed_coverage_margin_to_t_pp": 100 * w["signed_margin_to_t"] if w and task == MAX_COVERAGE else None,
               "active_epigraph_activation_degrees": " | ".join(f"{g:g}" for g in active_epigraph),
               "nonuniform_footprint_saving_cm2": 100 * (uniform["folded_footprint"] - nonuniform["folded_footprint"])
               if task == MIN_AREA and uniform and nonuniform else None,
               "nonuniform_footprint_saving_percent": 100 * (1 - nonuniform["folded_footprint"] / uniform["folded_footprint"])
               if task == MIN_AREA and uniform and nonuniform else None,
               "nonuniform_coverage_gain_pp": 100 * (nonuniform["worst_coverage"]["value"] - uniform["worst_coverage"]["value"])
               if task == MAX_COVERAGE and uniform and nonuniform else None,
               "solve_rounds": len(cell["rounds"]),
               "local_geometry_evaluations": sum(r["local_geometry_evaluations"] for r in cell["rounds"]),
               "local_geometry_failures": sum(r["local_geometry_failures"] for r in cell["rounds"]),
               "slsqp_starts": sum(len(r["runs"]) for r in cell["rounds"]),
               "finalist_checks": sum(len(r["checks"]) for r in cell["rounds"]),
               "winning_source": w["source"]["type"] if w else None, **measurement_columns(w)}


def recovery_rows(report):
    for layout in report["layouts"]:
        subset = [c for c in report["grid"] + report["refinement"] if c["layout"] == layout]
        for family in report["families"]:
            lo, hi, first = recovery_bracket(subset, family)
            w = first["winner"] if first else None
            yield {"panel_rows": layout[0], "panel_columns": layout[1], "family": family,
                   "lower_tested_cap_without_qualifying_design_cm2": lo,
                   "first_tested_passing_cap_cm2": hi, "bracket_width_cm2": hi - lo if hi is not None and lo is not None else None,
                   "actual_used_sheet_area_cm2": 100 * w["material_area"] if w else None,
                   "actual_folded_footprint_cm2": 100 * w["folded_footprint"] if w else None,
                   "worst_coverage_percent": 100 * w["worst_coverage"]["value"] if w else None,
                   "winning_task": first["task"] if first else None,
                   "cap_refinements_at_layout": len({c["cap_cm2"] for c in subset if c["stage"] == "cap_refinement"}),
                   "status": "verified" if first else "unresolved"}


def smallest_38(cells):
    """Use a verified witness from either objective when it clears 38%."""
    options = [c for c in cells if c["winner"] and c["winner"]["worst_coverage"]["value"] >= COVERAGE]
    return min(options, key=lambda c: c["winner"]["folded_footprint"], default=None)


def layout_ranking_rows(report):
    for cap in report["shared_material_caps_cm2"]:
        shared = [c for c in report["grid"] if c["cap_cm2"] == cap]
        ranks = []
        for layout in report["layouts"]:
            for family in report["families"]:
                best = smallest_38(c for c in shared if c["layout"] == layout and c["family"] == family)
                ranks.append((layout, family, best))
        sorted_ranks = sorted(ranks, key=lambda r: r[2]["winner"]["folded_footprint"] if r[2] else float("inf"))
        for r, (layout, family, c) in enumerate(sorted_ranks, 1):
            w = c["winner"] if c else None
            yield {"sheet_cap_cm2": cap, "rank": r if w else None, "panel_rows": layout[0], "panel_columns": layout[1],
                   "family": family, "status": "verified" if w else "unresolved",
                   "folded_footprint_cm2": 100 * w["folded_footprint"] if w else None,
                   "worst_coverage_percent": 100 * w["worst_coverage"]["value"] if w else None,
                   "winning_task": c["task"] if c else None}


def plot_footprint(report, path):
    cells = report["grid"] + report["refinement"]
    fig, axes = plt.subplots(1, 3, sharex=True, sharey=True, figsize=(12.3, 4.85), layout="constrained")
    for ax, layout in zip(axes, report["layouts"]):
        subset = [c for c in cells if c["layout"] == layout]
        caps = sorted({c["cap_cm2"] for c in subset})
        for i, (family, color) in enumerate(zip(report["families"], ("#214c78", "#ac5129"))):
            results = [smallest_38(c for c in subset if c["family"] == family and c["cap_cm2"] == cap) for cap in caps]
            y = [100 * c["winner"]["folded_footprint"] if c else np.nan for c in results]
            label = "Uniform Miura" if family == "uniform" else "One adjustment"
            ax.plot(caps, y, "o-", color=color, markersize=4.8, linewidth=1.45, label=label)
            for cap, value in zip(caps, y):
                if np.isnan(value):
                    ax.scatter(cap + (i - .5) * .46, .04 + .033 * i, transform=ax.get_xaxis_transform(),
                               color=color, marker="x", s=31)
        ax.axhline(120, color="#667367", linestyle=":", linewidth=1)
        ax.set_title(f"{layout[0]} × {layout[1]} panels")
        ax.set_xlabel("Sheet-area cap (cm²)")
        ax.set_xticks(report["shared_material_caps_cm2"])
        ax.set_xlim(min(caps) - 2.2, max(caps) + 2.2)
        ax.grid(axis="y", alpha=.19)
        ax.margins(y=.16)
    axes[0].set_ylabel("Smallest verified folded footprint (cm²)")
    axes[2].legend(loc="upper right", fontsize=8)
    fig.suptitle("Smallest folded packages meeting 38% sampled deployed coverage", weight="bold")
    fig.supxlabel("Dotted line marks 120 cm². × marks an unresolved search. Intermediate markers are tested refinement caps.",
                  fontsize=9)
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
    write_csv(root / "first_passing_caps.csv", recovery_rows(report))
    write_csv(root / "layout_rankings.csv", layout_ranking_rows(report))
    plot_footprint(report, root / "footprint_at_38_percent.png")
