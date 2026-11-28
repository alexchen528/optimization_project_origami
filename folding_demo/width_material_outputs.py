"""Tabular results and figures for the width–material study."""

import csv
import importlib.metadata
import json
import platform
from statistics import median

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

from .layout_sweep import CAP, FAMILIES
from .layout_verification_outputs import measurements
from .layout_sweep_outputs import write_csv
from .width_material_study import recovery_bracket
from .width_material_solver import EXPLORATION_BUDGET, LOCAL_BUDGET, METHODS, SOLVER_CASES, SOLVER_SEEDS


def measurement_columns(w):
    values = measurements(w)
    values.pop("material_over_original_cap_cm2")
    return {**values, "original_material_margin_cm2": 100 * w["original_cap_margin"] if w else None,
            "guarded_material_margin_cm2": 100 * w["guarded_cap_margin"] if w else None,
            "guarded_max_normalized_violation": w["guarded_max_normalized_violation"] if w else None}


def area_cm2(w):
    return 100 * w["folded_footprint"] if w else None


def grid_rows(report):
    for cell in sorted([*report["grid"], *report["refinement"]], key=lambda c: (c["width_cm"], c["cap_cm2"])):
        for f, result in cell["families"].items():
            winner = result["winner"]
            yield {"minimum_width_cm": cell["width_cm"], "cap_cm2": cell["cap_cm2"], "stage": cell["stage"],
                   "family": f, "status": "verified" if winner else "unresolved",
                   "winner_region": result["winner_region"], "winner_source": winner["source"]["source"] if winner else None,
                   "guarded_sobol_candidates": result["guarded_sobol_candidates"],
                   "unique_ranked_candidates": result["unique_ranked_candidates"],
                   "slsqp_starts": len(result["starts"]), "checks": len(result["checks"]),
                   **measurement_columns(winner),
                   **{f"{name}_{k}": v for name, w in result["regions"].items()
                      for k, v in measurement_columns(w).items()}}


def recovery_rows(report):
    for width in report["widths_cm"]:
        shared = [c for c in report["grid"] if c["width_cm"] == width]
        extra = [c for c in report["refinement"] if c["width_cm"] == width]
        for family in FAMILIES:
            lo, hi = recovery_bracket(shared + extra, family)
            _, shared_first = recovery_bracket(shared, family)
            passing = next((c["families"][family]["regions"]["compact"] for c in shared + extra
                            if c["cap_cm2"] == hi), None)
            yield {"minimum_width_cm": width, "family": family, "smallest_shared_cap_verified_cm2": shared_first,
                   "lower_tested_cap_without_compact_cm2": lo, "smallest_tested_cap_with_compact_cm2": hi,
                   "bracket_width_cm2": hi - lo if hi is not None and lo is not None else None,
                   "added_cap_over_original_cm2": hi - CAP * 100 if hi is not None else None,
                   "compact_material_used_cm2": 100 * passing["material_area"] if passing else None,
                   "compact_footprint_cm2": area_cm2(passing),
                   "extra_shared_cap_values_at_width": len(extra),
                   "status": "compact verified" if hi is not None else "unresolved"}


def trial_rows(report):
    reference = {(c["width_cm"], c["cap_cm2"]): c["families"]["nonuniform"]["winner"] for c in report["grid"]}
    for r in report["solver_trials"]:
        w = r["winner"]
        ref = reference[r["width_cm"], r["cap_cm2"]]
        yield {**{k: r[k] for k in ("width_cm", "cap_cm2", "method", "seed")}, "status": "verified" if w else "unresolved",
               "compact_verified": r["compact"] is not None, "width_material_reference_cm2": area_cm2(ref),
               "guarded_feasible_pool_size": r["numerical_pool_unique"],
               "difference_from_reference_cm2": 100 * (w["folded_footprint"] - ref["folded_footprint"]) if w and ref else None,
               "best_guarded_footprint_cm2": 100 * r["best_guarded_footprint"] if r["best_guarded_footprint"] is not None else None,
               **{f"{phase}_{key}": r[phase][key] for phase in ("exploration", "local")
                  for key in ("distinct_geometry_evaluations", "geometry_failures", "cache_hits", "elapsed_seconds")},
               "slsqp_starts": len(r["starts"]), "verification_seconds": r["verification_seconds"],
               "elapsed_seconds": r["elapsed_seconds"], **measurement_columns(w)}


def solver_summary(rows):
    for width, cap in SOLVER_CASES:
        for method in METHODS:
            group = [r for r in rows if (r["width_cm"], r["cap_cm2"], r["method"]) == (width, cap, method)]
            areas = [r["folded_footprint_cm2"] for r in group if r["status"] == "verified"]
            yield {"width_cm": width, "cap_cm2": cap, "method": method, "trials": len(group),
                   "guarded_feasible_runs": sum(r["guarded_feasible_pool_size"] > 0 for r in group),
                   "verified_runs": len(areas), "compact_runs": sum(r["compact_verified"] for r in group),
                   "best_verified_footprint_cm2": min(areas, default=None),
                   "median_verified_footprint_cm2": median(areas) if areas else None,
                   "grid_reference_footprint_cm2": group[0]["width_material_reference_cm2"],
                   "median_exploration_evaluations": median(r["exploration_distinct_geometry_evaluations"] for r in group),
                   "median_local_evaluations": median(r["local_distinct_geometry_evaluations"] for r in group),
                   "median_wall_seconds": median(r["elapsed_seconds"] for r in group)}


def switch_rows(report):
    searches = [
        ({"width_cm": c["width_cm"], "cap_cm2": c["cap_cm2"], "family": f,
          "stage": c["stage"], "seed": None}, result["starts"])
        for c in [*report["grid"], *report["refinement"]] for f, result in c["families"].items()
    ] + [({"width_cm": r["width_cm"], "cap_cm2": r["cap_cm2"], "family": "nonuniform",
           "stage": r["method"], "seed": r["seed"]}, r["starts"]) for r in report["solver_trials"]]
    for context, starts in searches:
        for start in starts:
            for step in start["region_switches"]:
                yield {**context, "start_id": start["start_id"], "start_source": start["start"]["source"],
                       "callback_iteration": step["iteration"], "from_region": step["from"], "to_region": step["to"],
                       "a_cm": 10 * step["a"], "b_cm": 10 * step["b"],
                       "alpha_degrees": step["alpha_degrees"], "delta_degrees": step.get("delta_degrees", 0),
                       "folded_footprint_cm2": 100 * step["folded_footprint"] if step["geometry_valid"] else None,
                       "geometry_valid": step["geometry_valid"], "numerically_feasible": step["numerically_feasible"]}


def plot_grid(report, path):
    widths, caps = report["widths_cm"], report["shared_caps_cm2"]
    lookup = {(c["width_cm"], c["cap_cm2"]): c for c in report["grid"]}
    areas = [area_cm2(r["winner"]) for c in report["grid"] for r in c["families"].values() if r["winner"]]
    norm = Normalize(vmin=min(areas, default=0), vmax=max(areas, default=1))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), sharey=True, layout="constrained")
    for ax, family in zip(axes, FAMILIES):
        winners = [[lookup[w, cap]["families"][family] for w in widths] for cap in caps]
        z = np.array([[area_cm2(r["winner"]) for r in row] for row in winners], dtype=float)
        image = ax.imshow(z, origin="lower", aspect="auto", norm=norm,
                          cmap=plt.get_cmap("YlGnBu").with_extremes(bad="#e5e7eb"))
        for i, row in enumerate(winners):
            for j, result in enumerate(row):
                value = z[i, j]
                label = f"{value:.1f}\n{result['winner_region']}" if np.isfinite(value) else "Unresolved"
                ax.text(j, i, label, ha="center", va="center", fontsize=8, color="white" if norm(value) > .64 else "#15293e")
        ax.set_title(f"{family.capitalize()} Miura")
        ax.set_xticks(range(len(widths)), [f"{w:g}" for w in widths])
        ax.set_yticks(range(len(caps)), [f"{c:g}" if i else f"{c:.3f}" for i, c in enumerate(caps)])
        ax.set_xlabel("Required deployed width (cm)")
    axes[0].set_ylabel("Material cap (cm²)")
    fig.colorbar(image, ax=axes, label="Best verified folded footprint (cm²)", shrink=.82)
    fig.suptitle("4 × 4 Miura width–material trade-off · sampled activation 85°–95°", weight="bold")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_curve(report, path):
    rows = sorted((c for c in [*report["grid"], *report["refinement"]] if c["width_cm"] == 44.25),
                  key=lambda c: c["cap_cm2"])
    fig, axes = plt.subplots(1, 2, figsize=(10.7, 4.4), sharey=True, layout="constrained")
    for ax, family in zip(axes, FAMILIES):
        x = [c["cap_cm2"] for c in rows]
        results = [c["families"][family] for c in rows]
        for name, color in (("compact", "#16776e"), ("large", "#a74a22")):
            y = [area_cm2(r["regions"][name]) for r in results]
            ax.plot(x, y, "o--", color=color, markersize=4, linewidth=1, label=f"{name.capitalize()} region")
        y = [area_cm2(r["winner"]) for r in results]
        ax.plot(x, y, color="#203a60", linewidth=2, marker=".", label="Best verified")
        lo, hi = recovery_bracket(rows, family)
        if lo is not None and hi is not None:
            ax.axvspan(lo, hi, color="#e6b850", alpha=.5)
        ax.grid(axis="y", alpha=.22)
        ax.set_xlabel("Material cap (cm²)")
        ax.set_title(f"{family.capitalize()} Miura")
    axes[0].set_ylabel("Folded footprint (cm²)")
    axes[0].legend(fontsize=8)
    fig.suptitle("44.25 cm required width · sampled activation 85°–95°", weight="bold")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def save_outputs(report, root):
    root.mkdir(parents=True, exist_ok=True)
    report["runtime"] = {"python": platform.python_version(),
                         **{p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib")}}
    report["matched_budgets"] = {"exploration": EXPLORATION_BUDGET, "local_maximum": LOCAL_BUDGET,
                                 "seeds_per_case_and_method": SOLVER_SEEDS, "polish": False}
    with (root / "report.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, separators=(",", ":"), allow_nan=False)
        stream.write("\n")
    write_csv(root / "grid_summary.csv", grid_rows(report))
    write_csv(root / "compact_recovery.csv", recovery_rows(report))
    trials = list(trial_rows(report))
    write_csv(root / "solver_runs.csv", iter(trials))
    write_csv(root / "solver_summary.csv", solver_summary(trials))
    changes = list(switch_rows(report))
    if changes:
        write_csv(root / "region_switches.csv", iter(changes))
    else:
        with (root / "region_switches.csv").open("w", encoding="utf-8") as stream:
            csv.writer(stream).writerow(["No region transitions observed"])
    plot_grid(report, root / "width_material_map.png")
    plot_curve(report, root / "footprint_at_44_25.png")
