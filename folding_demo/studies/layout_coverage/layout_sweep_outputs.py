"""Export the layout sweep as tidy CSVs, a replayable report, and a heatmap."""

import csv
import json

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

from folding_demo.evaluate import parameters_dict


def case_fields(cell):
    return {k: cell[k] for k in ("panel_rows", "panel_columns", "minimum_width_cm",
                                 "activation_half_width_degrees", "family")}


def summary_row(cell):
    budgets = {b["sobol_budget"]: b for b in cell["budgets"]}
    w = cell["winner"] or {}
    p = w.get("parameters", {})
    width, length = w.get("worst_width", {}), w.get("worst_length", {})
    return {**case_fields(cell), "status": cell["status"], "winner_budget": cell["winner_budget"],
            "folded_footprint_cm2": 100 * w["folded_footprint"] if w else None,
            "material_used_cm2": 100 * w["material_area"] if w else None,
            "original_material_margin_cm2": 100 * w["original_cap_margin"] if w else None,
            "worst_deployed_width_cm": width.get("centimeters"),
            "worst_width_activation_gamma_degrees": width.get("activation_gamma_degrees"),
            "worst_deployed_length_cm": length.get("centimeters"),
            "worst_length_activation_gamma_degrees": length.get("activation_gamma_degrees"),
            "a_cm": 10 * p["a"] if p else None, "b_cm": 10 * p["b"] if p else None,
            "alpha_degrees": p.get("alpha_degrees"), "delta_degrees": p.get("delta_degrees", 0.0) if p else None,
            "active_guarded_constraints": "; ".join(w.get("active_guarded_constraints", [])),
            "collision_status": w.get("collision_status"),
            "nonuniform_savings_percent": cell["nonuniform_savings_percent"],
            **{f"best_{n}_footprint_cm2": 100 * budgets[n]["winner"]["folded_footprint"]
               if n in budgets and budgets[n]["winner"] else None for n in (512, 1024, 2048)},
            "relative_footprint_change_512_to_1024": cell["relative_footprint_change_512_to_1024"],
            "attempted_2048": 2048 in budgets}


def start_rows(cell):
    for run in cell["solves"]:
        start, solver = run["start"], run["solver"]
        p = parameters_dict(start["x"])
        yield {**case_fields(cell), "start_id": run["start_id"], "sobol_sample": start["sample"],
               "first_budget": run["first_budget"], "budgets_using_start": "; ".join(
                   str(b["sobol_budget"]) for b in cell["budgets"] if run["start_id"] in b["start_ids"]),
               "initial_a_cm": p["a"] * 10, "initial_b_cm": p["b"] * 10,
               "initial_alpha_degrees": p["alpha_degrees"], "initial_delta_degrees": p.get("delta_degrees", 0.0),
               "required_scale": start["required_scale"], "maximum_scale": start["maximum_scale"],
               "start_scale": start["start_scale"], "initial_numerically_feasible": run["initial_numerically_feasible"],
               "solver_success": solver["success"], "solver_status": solver["status"], "solver_message": solver["message"],
               "solver_iterations": solver["iterations"], "returned_numerically_feasible": run["returned_numerically_feasible"],
               "returned_max_normalized_violation": run["returned_max_normalized_violation"],
               "best_numerical_footprint_cm2": 100 * run["best_numerical_footprint"]
               if run["best_numerical_footprint"] is not None else None,
               **run["counts"], "elapsed_seconds": run["elapsed_seconds"]}


def save_heatmap(report, path):
    layouts, widths = report["layouts"], report["minimum_widths_cm"]
    lookup = {(c["panel_rows"], c["panel_columns"], c["minimum_width_cm"], c["activation_half_width_degrees"]):
              c["nonuniform_savings_percent"] for c in report["cases"]}
    arrays = [np.array([[lookup[(*layout, w, h)] for w in widths] for layout in layouts], dtype=float)
              for h in report["activation_half_widths_degrees"]]
    finite = np.concatenate([a[np.isfinite(a)] for a in arrays])
    norm = Normalize(vmin=min(0.0, finite.min(initial=0.0)), vmax=max(1.0, finite.max(initial=1.0)))
    cmap = plt.get_cmap("YlGnBu").with_extremes(bad="#e4e7ec")
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.4), sharey=True, layout="constrained")
    fig.suptitle("Folded footprint savings from one boundary angle adjustment", fontsize=14, weight="bold")
    for ax, values, title in zip(axes, arrays, ("Activation at 90°", "Activation sampled from 85° to 95°")):
        image = ax.imshow(values, cmap=cmap, norm=norm, aspect="auto")
        ax.set_title(title, pad=13)
        ax.set_xlabel("Minimum deployed width (cm)", labelpad=8)
        ax.set_xticks(range(len(widths)), [f"{w:g}" for w in widths])
        ax.set_yticks(range(len(layouts)), [f"{r} × {c}" for r, c in layouts])
        for (y, x), value in np.ndenumerate(values):
            if np.isnan(value):
                ax.text(x, y, "Missing\npair", ha="center", va="center", color="#484f59", fontsize=9)
            else:
                ax.text(x, y, f"{value:.1f}%", ha="center", va="center", weight="bold",
                        color="white" if norm(value) > 0.64 else "#172a3e")
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
    axes[0].set_ylabel("Panel layout (rows × columns)", labelpad=9)
    fig.colorbar(image, ax=axes, label="Savings relative to verified uniform design (%)", shrink=0.85)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def write_csv(path, rows):
    first = next(rows)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(first))
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)


def save_outputs(report, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    with (output_dir / "report.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    write_csv(output_dir / "summary.csv", (summary_row(c) for c in report["cases"]))
    write_csv(output_dir / "per_start_results.csv", (r for c in report["cases"] for r in start_rows(c)))
    save_heatmap(report, output_dir / "footprint_savings.png")
