"""Tables and common-scale geometry figure for the inverse material study."""

import importlib.metadata
import json
import platform

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch, Rectangle
import numpy as np

from folding_demo.adapter import MiuraDemo, UPSTREAM_COMMIT
from folding_demo.evaluate import parameters_vector
from .layout_coverage_study import MIN_AREA
from .layout_sweep_outputs import write_csv
from folding_demo.projected_coverage import coverage_geometry

REPRODUCTION = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
                "-n origami python -m folding_demo.material_threshold_study --workers 5")


def margin_columns(w):
    for label in ("original", "guarded"):
        margins = w[f"{label}_physical_margins"] if w else {}
        for name in ("coverage_percentage_points", "width_cm", "length_cm", "footprint_cm2", "material_ceiling_cm2"):
            yield f"{label}_signed_{name}_margin", margins.get(name)
        panels = margins.get("panel_margins_cm_or_degrees", {})
        for kind, unit in (("edge", "cm"), ("corner", "degrees")):
            for side in ("lower", "upper"):
                yield (f"{label}_worst_panel_{kind}_{side}_margin_{unit}",
                       min((v for k, v in panels.items() if f"_{kind}_" in k and k.endswith("_" + side)), default=None))


def designs(report):
    for row in report["references"]:
        yield "replayed_reference", row["cap_cm2"], None, row["task"], row["design"], row["differences"]
    for c in report["cases"]:
        yield "inverse_solution", None, 100 * c["coverage_requirement"], "minimize_sheet_area", c["winner"], None


def design_rows(report):
    for kind, cap, required, task, w, replay in designs(report):
        p = w["parameters"] if w else {}
        dense = w["worst_coverage"] if w else {}
        yield {"design_type": kind, "prior_cap_cm2": cap, "requested_coverage_percent": required, "task": task,
               "status": "verified" if w else "unresolved", "geometry_regime": w["geometry_regime"] if w else None,
               "a_cm": 10*p["a"] if w else None, "b_cm": 10*p["b"] if w else None,
               "a_over_b": w["a_over_b"] if w else None, "alpha_degrees": p.get("alpha_degrees"),
               "delta_degrees": p.get("delta_degrees"), "actual_material_cm2": 100*w["material_area"] if w else None,
               "actual_footprint_cm2": 100*w["folded_footprint"] if w else None,
               "worst_coverage_percent": 100*dense["value"] if w else None,
               "worst_coverage_activation_degrees": dense.get("activation_gamma_degrees"),
               "worst_width_cm": w["worst_width"]["centimeters"] if w else None,
               "worst_length_cm": w["worst_length"]["centimeters"] if w else None,
               "coverage_margin_to_38_pp": w["coverage_margin_to_38_pp"] if w else None,
               "footprint_margin_to_120_cm2": w["footprint_margin_to_120_cm2"] if w else None,
               **dict(margin_columns(w)),
               "active_guarded_constraints": " | ".join(w["active_guarded_constraints"]) if w else None,
               "worst_guarded_normalized_violation": w["guarded_max_normalized_violation"] if w else None,
               "collision_status": w["collision_status"] if w else None,
               **{f"replay_difference_{m}": (replay or {}).get(m)
                  for m in ("folded_footprint_cm2", "material_cm2", "coverage_pp", "a_over_b")}}


def start_rows(report):
    for c in report["cases"]:
        for i, rd in enumerate(c["rounds"]):
            for r in rd["runs"]:
                yield {"target_coverage_percent": 100*c["coverage_requirement"], "solve_round": i,
                       "start_id": r["start_id"], "source": r["start"]["source"],
                       "initial_regime": r["initial_regime"], "initial_a_over_b": r["initial_a_over_b"],
                       "initial_verified": r["start_verified"],
                       "verified_start_area_cm2": 100*r["verified_start_material"] if r["start_verified"] else None,
                       "solver_success": r["solver"]["success"], "solver_status": r["solver"]["status"],
                       "solver_message": r["solver"]["message"], "returned_regime": r["returned_regime"],
                       "returned_a_over_b": r["returned_a_over_b"],
                       "returned_guarded_feasible": r["returned_numerically_feasible"],
                       "returned_material_cm2": 100*r["returned_material"] if r["returned_material"] is not None else None,
                       "returned_footprint_cm2": 100*r["returned_footprint"] if r["returned_footprint"] is not None else None,
                       "returned_grid_coverage_percent": 100*r["returned_grid_coverage"] if r["returned_grid_coverage"] is not None else None,
                       "best_guarded_material_in_run_cm2": 100*r["best_guarded_material_in_run"]
                       if r["best_guarded_material_in_run"] is not None else None,
                       "excess_to_own_verified_start_cm2": r["excess_to_own_verified_start_cm2"],
                       "excess_to_best_verified_start_cm2": r["excess_to_best_verified_start_cm2"],
                       "local_geometry_evaluations_new": r["counts"]["new_geometry_evaluations"],
                       "solver_runtime_seconds": r["elapsed_seconds"]}


def plot_explanation(large, large_check, compact, compact_check, path):
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 8.2), sharex="row", sharey="row", layout="constrained")
    deployed_extents, folded_extents = [], []
    for col, (name, w, check) in enumerate((("Large package at the 1,085 cm² cap", large, large_check),
                                          ("Minimum-material compact witness", compact, compact_check))):
        p = w["parameters"]
        model = MiuraDemo(*parameters_vector(p))
        dense = check["dense_deployment"]
        bounds = np.array(dense["coverage_target_bounds"])
        center = bounds.mean(axis=0)
        worst = dense["worst_coverage"]
        vertices = model.fold(worst["activation_gamma_radians"])
        _, covered = coverage_geometry(vertices, model.faces, bounds, pieces=True)
        limits = 10 * (bounds - center)
        extent = limits[1] - limits[0]
        ax = axes[0, col]
        ax.add_patch(Rectangle(limits[0], *extent, facecolor="#f5d9c3", edgecolor="none"))
        ax.add_collection(PolyCollection([10*(t-center) for t in covered], facecolors="#75bba9",
                                         edgecolors="face", linewidths=.2))
        deployed = 10 * (vertices[:, :2] - center)
        ax.add_collection(PolyCollection(deployed[model.faces], facecolors="none",
                                         edgecolors="#2a4756", linewidths=.45, alpha=.55))
        ax.add_patch(Rectangle(limits[0], *extent, facecolor="none", edgecolor="#263b4c", linewidth=1.2))
        deployed_extents.extend((limits, deployed))
        ax.set_title(f"{name}\na={10*p['a']:.2f} cm, b={10*p['b']:.2f} cm · {100*w['material_area']:.2f} cm² sheet\n"
                     f"{100*worst['value']:.4f}% covered at {worst['activation_gamma_degrees']:g}°", fontsize=10.5)
        ax.set_xlabel("Anchor X relative to target center (cm)", fontsize=9)

        ax = axes[1, col]
        folded = 10 * model.fold(np.pi)[:, :2]
        low, high = folded.min(axis=0), folded.max(axis=0)
        span = high - low
        folded -= (low + high) / 2
        ax.add_collection(PolyCollection(folded[model.faces], facecolors="#dae6f2",
                                         edgecolors="#2f597b", linewidths=.52, alpha=.55))
        ax.add_patch(Rectangle(-span/2, *span, facecolor="none", edgecolor="#213a59", linewidth=1.6))
        folded_extents.append(folded)
        ax.set_title(f"Folded at 180° · {100*w['folded_footprint']:.2f} cm²\n"
                     f"Enclosing rectangle {span[0]:.2f} × {span[1]:.2f} cm", fontsize=10.5)
        ax.set_xlabel("Anchor X relative to folded box center (cm)", fontsize=9)

    for row, cloud, ylab in zip(axes, (deployed_extents, folded_extents),
                                ("Anchor Y from target center (cm)", "Anchor Y from folded box center (cm)")):
        data = np.concatenate(cloud)
        low, high = data.min(axis=0) - 1.5, data.max(axis=0) + 1.5
        row[0].set(xlim=(low[0], high[0]), ylim=(low[1], high[1]), ylabel=ylab)
        for ax in row:
            ax.set_aspect("equal", adjustable="box")
            ax.tick_params(labelsize=8)
    fig.legend(handles=[Patch(facecolor="#75bba9", label="Covered target"),
                        Patch(facecolor="#f5d9c3", label="Target gaps"),
                        Patch(facecolor="#dae6f2", edgecolor="#213a59", label="Folded panels and enclosing rectangle")],
               loc="outside lower center", ncols=3, frameon=False, fontsize=9)
    fig.suptitle("Two ways to cover 38% of the deployed target", weight="bold", fontsize=15)
    fig.savefig(path, dpi=190)
    plt.close(fig)


def save_outputs(report, root):
    root.mkdir(parents=True, exist_ok=True)
    report["runtime"] = {"python": platform.python_version(), "upstream_commit": UPSTREAM_COMMIT,
                         **{p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib")}}
    (root / "reproduce.txt").write_text(REPRODUCTION + "\n", encoding="utf-8")
    with (root / "report.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    write_csv(root / "designs.csv", design_rows(report))
    write_csv(root / "per_start_results.csv", start_rows(report))
    bulky = next(r for r in report["references"] if r["cap_cm2"] == 1085 and r["task"] == MIN_AREA)
    compact = report["cases"][1]
    if bulky["design"] and compact["winner"]:
        w = compact["winner"]
        check = compact.get("stronger_target_cross_check") if compact.get("retained_stronger_target_witness") else (
            compact["rounds"][w["round"]]["checks"][w["check_id"] - 1])
        plot_explanation(bulky["design"], bulky["verification"], w, check, root / "mechanism.png")
