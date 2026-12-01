"""Export the price diagnostics and verified perturbation comparisons."""

import importlib.metadata
import json
import platform

import matplotlib.pyplot as plt
import numpy as np

from folding_demo.adapter import UPSTREAM_COMMIT
from .layout_sweep_outputs import write_csv

REPRODUCTION = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
                "-n origami python -m folding_demo.constraint_sensitivity_study --workers 8")


def results_rows(report):
    for row in report["comparisons"]:
        winner = row["winner"]
        values = {} if winner is None else winner["parameters"]
        change = row["actual_parameter_change"]
        old_active = report["baseline_rebuild"]["winner"]["active_guarded_constraints"]
        yield {**{k: row[k] for k in ("label", "width_change_mm", "length_change_mm", "coverage_change_pp",
                                      "prediction_cm2", "measured_cm2", "signed_error_cm2",
                                      "repeatability_yardstick_cm2", "error_exceeds_repeatability")},
               "status": "verified" if winner else "unresolved",
               "actual_material_cm2": 100*winner["material_area"] if winner else None,
               "folded_footprint_cm2": 100*winner["folded_footprint"] if winner else None,
               "a_mm": 100*values["a"] if winner else None, "b_mm": 100*values["b"] if winner else None,
               "alpha_degrees": values.get("alpha_degrees"), "delta_degrees": values.get("delta_degrees"),
               "a_change_mm": 100*change[0] if change else None, "b_change_mm": 100*change[1] if change else None,
               "alpha_change_degrees": float(np.rad2deg(change[2])) if change else None,
               "delta_change_degrees": float(np.rad2deg(change[3])) if change else None,
               "material_contribution_a_cm2": row["first_order_material_contributions_at_actual_change_cm2"][0] if change else None,
               "material_contribution_b_cm2": row["first_order_material_contributions_at_actual_change_cm2"][1] if change else None,
               "material_contribution_alpha_cm2": row["first_order_material_contributions_at_actual_change_cm2"][2] if change else None,
               "material_contribution_delta_cm2": row["first_order_material_contributions_at_actual_change_cm2"][3] if change else None,
               "geometry_regime": winner["geometry_regime"] if winner else None,
               "worst_width_cm": winner["worst_width"]["centimeters"] if winner else None,
               "worst_width_gamma_deg": winner["worst_width"]["activation_gamma_degrees"] if winner else None,
               "worst_length_cm": winner["worst_length"]["centimeters"] if winner else None,
               "worst_length_gamma_deg": winner["worst_length"]["activation_gamma_degrees"] if winner else None,
               "worst_coverage_percent": 100*winner["worst_coverage"]["value"] if winner else None,
               "worst_coverage_gamma_deg": winner["worst_coverage"]["activation_gamma_degrees"] if winner else None,
               "active_constraints_changed": winner["active_guarded_constraints"] != old_active if winner else None,
               "active_guarded_constraints": " | ".join(winner["active_guarded_constraints"]) if winner else None,
               **{f"{limit}_signed_{key}_margin": winner[f"{limit}_physical_margins"][key] if winner else None
                  for limit in ("original", "guarded") for key in ("width_cm", "length_cm", "coverage_percentage_points", "footprint_cm2")}}


def prices_rows(report):
    local = report["derivatives"]
    for step in local["step_results"]:
        for stencil, fit in step["fits"].items():
            for constraint, value in zip(local["active_row_order"], fit["multipliers"]):
                yield {"step_repository_units": step["step"], "stencil": stencil, "constraint": constraint,
                       "multiplier_cm2_per_physical_constraint_unit": value,
                       "scaled_jacobian_rank": fit["rank"], "scaled_condition_2": fit["scaled_condition_2"],
                       "scaled_stationarity_residual_norm": fit["scaled_stationarity_residual_norm"],
                       "max_scaled_corner_gradient_deviation": step["max_scaled_corner_row_deviation"]}


def save_plot(report, path):
    figure, axes = plt.subplots(1, 3, figsize=(11.3, 4.3), layout="constrained")
    for axis, (i, title, changes) in zip(axes, (
        (0, "Width requirement", ("−1 mm", "+1 mm")),
        (2, "Length requirement", ("−1 mm", "+1 mm")),
        (4, "Coverage requirement", ("−0.05 pp", "+0.05 pp")),
    )):
        rows = report["comparisons"][i:i+2]
        x = np.arange(2)
        w = .31
        axis.bar(x-w/2, [r["prediction_cm2"] for r in rows], w, label="Local KKT prediction", color="#869fba")
        axis.bar(x+w/2, [r["measured_cm2"] if r["measured_cm2"] is not None else np.nan for r in rows], w,
                 label="Verified change", color="#277967")
        axis.axhline(0, lw=.8, color="#4b5563")
        axis.set_title(title, fontsize=11)
        axis.set_xticks(x, changes)
        axis.grid(axis="y", alpha=.21)
        axis.set_axisbelow(True)
        for j, r in enumerate(rows):
            value = r["measured_cm2"]
            if value is None:
                axis.text(j+w/2, 0, "Unresolved", ha="center", va="bottom", fontsize=8)
                continue
            axis.annotate(f"{value:+.4f}", (j+w/2, value), xytext=(0, 4 if value >= 0 else -4),
                          textcoords="offset points", ha="center", va="bottom" if value >= 0 else "top", fontsize=8)
        axis.margins(y=.23)
    axes[0].set_ylabel("Change in sheet area (cm²)")
    axes[-1].legend(loc="upper left", fontsize=8, frameon=False)
    figure.suptitle("4 × 4 compact design · local prices versus verified changes", weight="bold")
    figure.supxlabel("Panels use separate vertical scales. pp = percentage points.", fontsize=8.5)
    figure.savefig(path, dpi=185)
    plt.close(figure)


def save_outputs(report, root):
    root.mkdir(parents=True, exist_ok=True)
    report["runtime"] = {"python": platform.python_version(), "upstream_commit": UPSTREAM_COMMIT,
                         **{p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib")}}
    with (root / "report.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, separators=(",", ":"), allow_nan=False)
        stream.write("\n")
    (root / "reproduce.txt").write_text(REPRODUCTION + "\n", encoding="utf-8")
    write_csv(root / "results.csv", results_rows(report))
    write_csv(root / "shadow_prices.csv", prices_rows(report))
    save_plot(report, root / "predicted_vs_measured.png")
