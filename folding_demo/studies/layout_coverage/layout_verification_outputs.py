"""Human-readable exports for the layout verification study."""

import json

import matplotlib.pyplot as plt

from folding_demo.evaluate import parameters_dict
from .layout_sweep import CAP, FAMILIES
from .layout_sweep_outputs import write_csv
from .layout_verification import CONTROL, load_reference, pool_outcomes


def case_fields(key):
    layout, width, half, family = key
    return {"panel_rows": layout[0], "panel_columns": layout[1],
            "minimum_width_cm": width, "activation_half_width_degrees": half, "family": family}


def measurements(winner):
    w = winner or {}
    p = w.get("parameters", {})
    width, length = w.get("worst_width", {}), w.get("worst_length", {})
    return {"folded_footprint_cm2": 100 * w["folded_footprint"] if w else None,
            "material_area_cm2": 100 * w["material_area"] if w else None,
            "material_over_original_cap_cm2": 100 * (w["material_area"] - CAP) if w else None,
            "worst_deployed_width_cm": width.get("centimeters"),
            "worst_width_signed_margin_cm": 10 * width["signed_margin"] if width else None,
            "worst_width_gamma_degrees": width.get("activation_gamma_degrees"),
            "worst_deployed_length_cm": length.get("centimeters"),
            "worst_length_signed_margin_cm": 10 * length["signed_margin"] if length else None,
            "worst_length_gamma_degrees": length.get("activation_gamma_degrees"),
            "a_cm": 10 * p["a"] if p else None, "b_cm": 10 * p["b"] if p else None,
            "alpha_degrees": p.get("alpha_degrees"), "delta_degrees": p.get("delta_degrees", 0) if p else None,
            "active_guarded_constraints": " | ".join(w.get("active_guarded_constraints", ())),
            "collision_status": w.get("collision_status")}


def status(winner):
    return "verified design found" if winner else "no verified design found"


def summary_rows(report, committed):
    diagnostic = {r["key"]: r for r in report["min_material"]}
    for case in sorted(report["original_cap"], key=lambda r: r["key"]):
        lifted = diagnostic.get(case["key"], {})
        w = case["winner"] or lifted.get("recovered")
        yield {**case_fields(case["key"]), "study": "missing_case_recheck",
               "status": status(w),
               "winning_search": case["winner_group"] if case["winner"] else "minimum_material_diagnostic" if w else None,
               **measurements(w),
               "diagnostic_status": status(lifted["winner"]) if lifted else "not needed",
               **{f"diagnostic_{k}": v for k, v in measurements(lifted.get("winner")).items()},
               "committed_folded_footprint_cm2": None, "footprint_change_vs_committed_percent": None,
               "nonuniform_savings_percent": None, "committed_savings_percent": None}
    best = pool_outcomes(report["width_study"])
    comparisons = {r["width_cm"]: r for r in report["width_comparisons"]}
    for key, row in sorted(best.items()):
        w = row["winner"] if row else None
        comparison = comparisons[key[1]]
        original = committed.get(key, {}).get("folded_footprint_cm2")
        original = float(original) if original else None
        yield {**case_fields(key), "study": "width_study", "status": status(w),
               "winning_search": f"{row['stage']}/{row['winner_group']}" if w else None,
               **measurements(w), "diagnostic_status": None,
               **{f"diagnostic_{k}": v for k, v in measurements(None).items()},
               "committed_folded_footprint_cm2": original,
               "footprint_change_vs_committed_percent": 100 * (100 * w["folded_footprint"] / original - 1)
               if w and original else None,
               "nonuniform_savings_percent": comparison["savings_percent"],
               "committed_savings_percent": comparison["committed_savings_percent"]}


def seed_rows(all_cases):
    for case in all_cases:
        for group in case["groups"]:
            w = group["winner"]
            numeric = group["best_numerical"]
            yield {**case_fields(case["key"]), "stage": case["stage"], "objective": case["objective"],
                   "group": group["group"], "seed": group["seed"],
                   "starts": len(group["start_ids"]), "valid_reference_shapes": group["reference_shapes_valid"],
                   "feasible_scaled_shapes": group["scaled_shapes_feasible"],
                   "unique_numerical_candidates": group["numerical_candidates_unique"],
                   "best_numerical_objective_cm2": 100 * numeric["objective"] if numeric else None,
                   "ranked_verification_attempts": len(group["attempts"]),
                   "status": status(w), "source": w["source"]["source"] if w else None,
                   **measurements(w)}


def start_rows(all_cases):
    for case in all_cases:
        for r in case["starts"]:
            start, returned = r["start"], r["returned_parameters"] or {}
            p = parameters_dict(start["x"])
            best = r["best_numerical"]
            yield {**case_fields(case["key"]), "stage": case["stage"], "group": start["group"],
                   "seed": start["seed"], "start_id": r["start_id"], "sobol_sample": start.get("sample"),
                   "source": start["source"], "source_width_cm": start.get("source_width_cm"),
                   "source_activation_half_width": start.get("source_activation_half_width"),
                   "a_cm": p["a"] * 10, "b_cm": p["b"] * 10, "alpha_degrees": p["alpha_degrees"],
                   "delta_degrees": p.get("delta_degrees", 0), "started_guarded_feasible": r["initial_numerically_feasible"],
                   "solver_success": r["solver"]["success"], "solver_status": r["solver"]["status"],
                   "solver_message": r["solver"]["message"], "solver_iterations": r["solver"]["iterations"],
                   "returned_guarded_feasible": r["returned_numerically_feasible"],
                   "returned_max_normalized_violation": r["returned_max_normalized_violation"],
                   "returned_a_cm": 10 * returned["a"] if returned else None,
                   "returned_b_cm": 10 * returned["b"] if returned else None,
                   "returned_alpha_degrees": returned.get("alpha_degrees"),
                   "returned_delta_degrees": returned.get("delta_degrees", 0) if returned else None,
                   "best_numerical_footprint_cm2": 100 * best["folded_footprint"] if best else None,
                   "best_numerical_material_cm2": 100 * best["material_area"] if best else None,
                   **r["counts"], "elapsed_seconds": r["elapsed_seconds"]}


def save_width_plot(report, path):
    study = report["width_study"]
    best = pool_outcomes(study)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True, layout="constrained")
    for ax, family in zip(axes, FAMILIES):
        points = sorted((key[1], r["winner"]["folded_footprint"] * 100)
                        for key, r in best.items() if key[3] == family and r)
        series = [(x, y) for x, y in points if x != CONTROL]
        ax.plot(*zip(*series), color="#19365c", marker="o", linewidth=1.7, label="Best verified")
        control = [(x, y) for x, y in points if x == CONTROL]
        if control:
            ax.scatter(*zip(*control), color="#19365c", marker="s", label="40 cm control")
        for direction, marker, color in (("warm_up", "^", "#a24726"), ("warm_down", "v", "#1c786e")):
            warm = sorted((r["key"][1], r["winner"]["folded_footprint"] * 100 if r["winner"] else float("nan"))
                          for r in study if r["key"][3] == family and r["stage"] == direction)
            ax.plot(*zip(*warm), color=color, alpha=.78, linestyle="--", marker=marker, markersize=5,
                    linewidth=1, label="Warm start, increasing width" if direction == "warm_up"
                    else "Warm start, decreasing width")
        _, lo, hi = report["final_jump_brackets"][family]
        if lo is not None and report["initial_jump_brackets"][family][0] >= report["refinement_threshold_fraction"]:
            ax.axvspan(lo, hi, color="#d7b552", alpha=.22)
        ax.set_title("Uniform Miura" if family == "uniform" else "Nonuniform Miura")
        ax.set_xlabel("Required deployed width (cm)")
        ax.grid(axis="y", alpha=.25)
        ax.set_xlim(39.75, 45.15)
    axes[0].set_ylabel("Verified folded footprint (cm²)")
    axes[1].legend(loc="center left", fontsize=8)
    fig.suptitle("4 × 4 Miura at the original material cap · activation sampled from 85° to 95°", weight="bold")
    fig.savefig(path, dpi=190)
    plt.close(fig)


def save_outputs(report, root):
    root.mkdir(parents=True, exist_ok=True)
    all_cases = [*report["original_cap"], *report["min_material"], *report["width_study"]]
    with (root / "report.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, separators=(",", ":"), allow_nan=False)
        stream.write("\n")
    committed, _, _, _ = load_reference()
    write_csv(root / "summary.csv", summary_rows(report, committed))
    write_csv(root / "per_seed_results.csv", seed_rows(all_cases))
    write_csv(root / "per_start_results.csv", start_rows(all_cases))
    save_width_plot(report, root / "width_footprint.png")
