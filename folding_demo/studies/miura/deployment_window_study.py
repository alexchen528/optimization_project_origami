"""Guarded deployment-activation windows and four crease-design delta settings."""

import argparse
import csv
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from .benchmark import verify_candidate
from folding_demo.config import NonuniformMiuraConfig, UniformMiuraConfig
from folding_demo.deployment import activation_grid, check_deployment_window
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.geometry import GeometryError
from .material_budget_sweep import active_constraints, pool_candidates
from folding_demo.optimize import optimize_design

MATERIAL_SWEEP = Path("outputs/material_budget_sweep/report.json")
RELATIVE_GUARD = 5e-6
ACTIVATION_HALF_WIDTHS = (0.0, 3.0, 5.0)
DESIGN_SETTINGS = (
    {"id": "uniform", "design_delta_bound_degrees": 0.0, "label": "Uniform: design delta = 0"},
    *({"id": f"nonuniform_delta_{d}", "design_delta_bound_degrees": float(d),
       "label": f"Nonuniform: design delta bound +/-{d} degrees"} for d in (5, 10, 15)),
)
# User-supplied scratch pilot: comparison only, never an optimizer input/target.
PILOT_FOOTPRINTS_CM2 = {"uniform": (109.95, 112.51, 115.39),
                        "nonuniform_delta_5": (104.84, 108.71, 114.06),
                        "nonuniform_delta_10": (95.20, 97.73, 101.09),
                        "nonuniform_delta_15": (94.79, 96.63, 97.93)}


def study_config(setting, half_width, cap, start, guarded=True, solve_angles=None):
    p = start["uniform_parameters"]
    initial = (p["a"], p["b"], p["alpha_radians"])
    if setting["design_delta_bound_degrees"] == 0:
        config = UniformMiuraConfig(initial=initial, enforce_panel_limits=True)
    else:
        bound = float(np.deg2rad(setting["design_delta_bound_degrees"]))
        config = NonuniformMiuraConfig(initial=initial + (0.0,),
                                      bounds=UniformMiuraConfig.bounds + ((-bound, bound),))
    guard = RELATIVE_GUARD if guarded else 0.0
    return replace(config, max_material_area=cap * (1 - guard),
                   min_width=4.0 * (1 + guard), min_length=3.0 * (1 + guard),
                   deployment_gammas=tuple(solve_angles) if solve_angles is not None else activation_grid(half_width, 5))


def solve_round(setting, half_width, cap, starts, angles, round_id, progress=None):
    runs = []
    for start in starts:
        config = study_config(setting, half_width, cap, start, solve_angles=angles)
        original = study_config(setting, half_width, cap, start, guarded=False, solve_angles=angles)
        initial_original = evaluate_design(config.initial, original)
        optimized = optimize_design(config)
        runs.append({"start_id": start["start_id"], "start_label": start["label"], "solve_round": round_id,
                     "starting_guarded_feasible": optimized["initial_design"]["numerically_feasible"],
                     "starting_original_grid_feasible": initial_original["numerically_feasible"],
                     "original_initial_evaluation": initial_original,
                     "best_guarded_numerically_feasible_area": min(
                         (r["folded_footprint"] for r in optimized["evaluation_trace"] if r["numerically_feasible"]), default=None),
                     "optimization": optimized})
        if progress:
            progress(f"{setting['id']} activation +/-{half_width:g} deg, round {round_id}, start {start['start_id']}: "
                     f"guarded start feasible={runs[-1]['starting_guarded_feasible']}, "
                     f"solver success={optimized['solver']['success']}, "
                     f"feasible designs={optimized['search_evaluation_counts']['numerically_feasible']}")
    return runs


def verify_window_candidate(x, original, half_width, solve_angles):
    """Apply the original thresholds, then the common path and collision checks."""
    fresh = evaluate_design(x, original)
    check = {"passed": False, "rejection_stage": None, "reason": None,
             "original_evaluation": fresh, "dense_deployment": None, "finalist_verification": None,
             "missed_deployment_violation": False}
    if not fresh["geometry_valid"] or not fresh["numerically_feasible"]:
        check.update(rejection_stage="original_geometry_or_constraints",
                     reason=fresh["failure_reason"] or "Original constraints failed")
    elif fresh["measurements"]["material_area"] > original.max_material_area:
        check.update(rejection_stage="original_material_cap", reason="Negative unguarded material-cap margin")
    elif original.max_folded_footprint is not None and fresh["constraint_margins"]["folded_footprint"] < 0:
        check.update(rejection_stage="original_footprint_cap", reason="Negative unguarded folded-footprint margin")
    else:
        try:
            dense = check_deployment_window(x, original, half_width)
        except GeometryError as error:
            dense = {"passed": False, "worst_violation": None, "geometry_error": str(error)}
        check["dense_deployment"] = dense
        if not dense["passed"]:
            check.update(rejection_stage="dense_deployment", reason="Original span thresholds failed on dense activation grid")
            worst = dense["worst_violation"]
            check["missed_deployment_violation"] = bool(worst and not any(
                abs(worst["activation_gamma_radians"] - g) <= 32 * np.finfo(float).eps for g in solve_angles))
            check["dense_deployment"] = {k: v for k, v in dense.items() if k != "states"}
        else:
            final = verify_candidate(x, original)
            check["finalist_verification"] = final
            check["passed"] = final["passed"]
            if not final["passed"]:
                check.update(rejection_stage="path_or_collision", reason=final["reason"])
    return check


def verify_window_pool(runs, setting, half_width, cap, starts, solve_angles, progress=None):
    """Dense original-threshold coverage precedes the common expensive finalist screen."""
    started = time.perf_counter()
    pool = pool_candidates(runs)
    ranked = sorted(pool, key=lambda c: (c["folded_footprint"], c["evaluation_index"]))
    original = study_config(setting, half_width, cap, starts[0], guarded=False, solve_angles=solve_angles)
    guarded = study_config(setting, half_width, cap, starts[0], solve_angles=solve_angles)
    checks, winner = [], None
    for rank, candidate in enumerate(ranked, start=1):
        if progress:
            progress(f"{setting['id']} activation +/-{half_width:g} deg: verifying candidate {rank}/{len(ranked)}, "
                     f"area={candidate['folded_footprint']:.10g}, start={candidate['start_id']}")
        x = parameters_vector(candidate["parameters"])
        check = verify_window_candidate(x, original, half_width, solve_angles)
        check.update(rank=rank, pooled_candidate_index=candidate["evaluation_index"],
                     start_id=candidate["start_id"], start_evaluation_index=candidate["start_evaluation_index"])
        fresh = check["original_evaluation"]
        checks.append(check)
        if check["passed"]:
            measured_guarded = evaluate_design(x, guarded)
            active, labels = active_constraints(measured_guarded, guarded.feasibility_tolerance)
            m = fresh["measurements"]
            maximum_angle = m["flat_mesh_features"]["maximum_acute_corner_angle_degrees"]
            winner = {"parameters": fresh["parameters"], "folded_footprint": m["folded"]["projected_rectangle_area"],
                      "folded_footprint_cm2": 100 * m["folded"]["projected_rectangle_area"],
                      "actual_sheet_area": m["material_area"], "actual_sheet_area_cm2": 100 * m["material_area"],
                      "original_cap_slack": cap - m["material_area"],
                      "guarded_cap_slack": guarded.max_material_area - m["material_area"],
                      "chosen_design_delta_degrees": fresh["parameters"].get("delta_degrees", 0.0),
                      "maximum_acute_panel_corner_degrees": maximum_angle,
                      "acute_panel_corner_limit_excess_degrees": max(0.0, maximum_angle - 80.0),
                      "panel_corner_80_degree_limit_active": any("_corner_" in k and k.endswith("_upper") for k in active),
                      "active_guarded_normalized_margins": active, "active_guarded_constraints": labels,
                      "original_max_normalized_violation": fresh["max_normalized_violation"],
                      "guarded_max_normalized_violation": measured_guarded["max_normalized_violation"],
                      "worst_width": check["dense_deployment"]["worst_width"],
                      "worst_length": check["dense_deployment"]["worst_length"],
                      "collision_status": check["finalist_verification"]["collision_screen"]["status"],
                      "start_id": candidate["start_id"], "start_evaluation_index": candidate["start_evaluation_index"],
                      "solve_round": runs[0]["solve_round"], "rank": rank,
                      "original_evaluation": fresh, "guarded_evaluation": measured_guarded}
            break
    return {"status": "verified_winner_found" if winner else "missing_verified_winner", "winner": winner,
            "pool_size": len(pool), "candidate_checks": checks,
            "rejected_candidates": sum(not c["passed"] for c in checks),
            "elapsed_seconds": time.perf_counter() - started}


def refinement_angle(verification):
    """At most one extra activation angle, chosen from actual missed dense flags."""
    missed = [c["dense_deployment"]["worst_violation"] for c in verification["candidate_checks"]
              if c["missed_deployment_violation"]]
    return min(missed, key=lambda w: w["normalized_margin"]) if missed else None


def run_cell(setting, half_width, cap, starts, progress=None):
    angles = activation_grid(half_width, 5)
    runs = solve_round(setting, half_width, cap, starts, angles, 0, progress)
    verification = verify_window_pool(runs, setting, half_width, cap, starts, angles, progress)
    result = {"design_setting": setting, "activation_half_width_degrees": half_width,
              "initial_solve_activation_gammas_radians": list(angles), "planned_runs": runs,
              "initial_verification": verification, "refinement": None,
              "winner": verification["winner"], "status": verification["status"]}
    worst = refinement_angle(verification) if verification["winner"] is None else None
    if worst is not None:
        refined_angles = tuple(sorted(set((*angles, worst["activation_gamma_radians"]))))
        if progress:
            progress(f"{setting['id']} activation +/-{half_width:g} deg: ONE refinement round at "
                     f"activation gamma={worst['activation_gamma_degrees']:.10g} degrees")
        refined_runs = solve_round(setting, half_width, cap, starts, refined_angles, 1, progress)
        refined = verify_window_pool(refined_runs, setting, half_width, cap, starts, refined_angles, progress)
        result["refinement"] = {"trigger": worst, "solve_activation_gammas_radians": list(refined_angles),
                                "runs": refined_runs, "verification": refined}
        result.update(winner=refined["winner"], status=refined["status"])
    return result


def nominal_reference_windows(saved_sweep, cap):
    """Existing tight-cap winners, measured across wider windows without redesign."""
    tight = saved_sweep["results"][0]
    rows = []
    for family in ("uniform", "nonuniform"):
        reference = tight["families"][family]["winner"]
        if reference is None:
            rows.append({"source_family": family, "status": "missing_nominal_reference"})
            continue
        setting = DESIGN_SETTINGS[0 if family == "uniform" else 1]
        for half_width in ACTIVATION_HALF_WIDTHS[1:]:
            config = study_config(setting, half_width, cap, saved_sweep["starts"][0], guarded=False)
            dense = check_deployment_window(parameters_vector(reference["parameters"]), config, half_width)
            rows.append({"source_family": family, "source": "saved material-sweep tight-cap nominal winner",
                         "parameters": reference["parameters"], "source_folded_footprint": reference["folded_footprint"],
                         "activation_half_width_degrees": half_width, "dense_deployment": dense})
    return rows


def add_comparisons(cells):
    lookup = {(c["design_setting"]["id"], c["activation_half_width_degrees"]): c for c in cells}
    for cell in cells:
        setting, half_width = cell["design_setting"]["id"], cell["activation_half_width_degrees"]
        w = cell["winner"]
        nominal = lookup[(setting, 0.0)]["winner"]
        uniform = lookup[("uniform", half_width)]["winner"]
        cell["footprint_penalty_relative_to_own_nominal_percent"] = 100 * (w["folded_footprint"] / nominal["folded_footprint"] - 1) if w and nominal else None
        cell["footprint_savings_vs_same_window_uniform_percent"] = 100 * (1 - w["folded_footprint"] / uniform["folded_footprint"]) if w and uniform else None
        pilot = PILOT_FOOTPRINTS_CM2[setting][ACTIVATION_HALF_WIDTHS.index(half_width)]
        cell["pilot_approximate_footprint_cm2"] = pilot
        cell["difference_from_pilot_cm2"] = w["folded_footprint_cm2"] - pilot if w else None


def run_study(material_sweep=MATERIAL_SWEEP, progress=None):
    started = time.perf_counter()
    path = Path(material_sweep)
    raw = path.read_bytes()
    saved = json.loads(raw)
    cap = saved["material_caps"][0]
    starts = saved["starts"]
    if len(starts) != 5:
        raise ValueError("The material-sweep input must supply the five paired starts")
    if progress:
        progress(f"Original cap={cap!r} area units = {100 * cap!r} cm^2; relative solve guard={RELATIVE_GUARD}")
    references = nominal_reference_windows(saved, cap)
    cells = [run_cell(setting, half_width, cap, starts, progress)
             for setting in DESIGN_SETTINGS for half_width in ACTIVATION_HALF_WIDTHS]
    add_comparisons(cells)
    planned_count = sum(len(c["planned_runs"]) for c in cells)
    refinement_count = sum(len(c["refinement"]["runs"]) for c in cells if c["refinement"])
    sample = cells[0]["planned_runs"][0]["optimization"]
    return {"experiment": "four design-delta settings x three activation-gamma windows x five fixed starts",
            "source_report": {"path": str(path.resolve()), "sha256": hashlib.sha256(raw).hexdigest(),
                              "input_unchanged": path.read_bytes() == raw},
            "original_material_cap": cap, "original_material_cap_cm2": 100 * cap,
            "original_minimum_width": 4.0, "original_minimum_length": 3.0,
            "guard": {"relative": RELATIVE_GUARD, "solve_material_cap": cap * (1 - RELATIVE_GUARD),
                      "solve_minimum_width": 4 * (1 + RELATIVE_GUARD), "solve_minimum_length": 3 * (1 + RELATIVE_GUARD)},
            "design_settings": list(DESIGN_SETTINGS), "activation_half_widths_degrees": list(ACTIVATION_HALF_WIDTHS),
            "starts": starts, "planned_solve_count": planned_count, "refinement_solve_count": refinement_count,
            "dense_deployment_rule": "401 evenly spaced activation values including center/endpoints, or one for nominal; original span margins >=0",
            "acceptance_rule": "original material margin >=0, dense original span margins >=0; existing 1e-6 numerical bounds/panel tolerance; existing path and 361-state collision screen",
            "refinement_rule": "only if no winner and a missed dense deployment violation; add the worst angle, rerun the same five starts once; retain planned and refinement records separately",
            "nominal_reference_window_assessments": references, "cells": cells,
            "pilot": {"source": "user-supplied approximate scratch-copy results", "footprints_cm2": PILOT_FOOTPRINTS_CM2,
                      "nonzero_window_starts": 3, "solve_activation_samples": 5, "deployment_verification_samples": 101,
                      "note": "sanity check only, no pilot parameters or search traces were supplied; formal results are independently verified"},
            "runtime": sample["runtime"], "upstream_commit": sample["upstream_commit"],
            "elapsed_seconds_excluding_export": time.perf_counter() - started,
            "scope": "+/-3 and +/-5 degrees are hypothetical activation errors; conclusions concern sampled activation values, not continuous intervals, layer ordering or finite thickness"}


def save_study(report, output_dir):
    from .deployment_window_plot import save_window_plot
    from folding_demo.output_paths import protect_inputs

    output_dir = Path(output_dir)
    protect_inputs(output_dir, ("report.json", "summary.csv", "per_start_results.csv",
                               "nominal_reference_windows.csv", "deployment_window_study.png"),
                   (report["source_report"]["path"],))
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    rows, per_start, reference_rows = [], [], []
    for cell in report["cells"]:
        w, setting = cell["winner"], cell["design_setting"]
        row = {"design_setting": setting["id"], "design_delta_bound_degrees": setting["design_delta_bound_degrees"],
               "activation_half_width_degrees": cell["activation_half_width_degrees"], "status": cell["status"],
               "footprint_penalty_relative_to_own_nominal_percent": cell["footprint_penalty_relative_to_own_nominal_percent"],
               "footprint_savings_vs_same_window_uniform_percent": cell["footprint_savings_vs_same_window_uniform_percent"],
               "pilot_approximate_footprint_cm2": cell["pilot_approximate_footprint_cm2"],
               "difference_from_pilot_cm2": cell["difference_from_pilot_cm2"]}
        for key in ("folded_footprint", "folded_footprint_cm2", "actual_sheet_area", "actual_sheet_area_cm2",
                    "original_cap_slack", "guarded_cap_slack", "chosen_design_delta_degrees",
                    "maximum_acute_panel_corner_degrees", "acute_panel_corner_limit_excess_degrees",
                    "panel_corner_80_degree_limit_active", "guarded_max_normalized_violation", "original_max_normalized_violation",
                    "collision_status", "start_id", "solve_round"):
            row[key] = w[key] if w else None
        row["active_guarded_constraints"] = "; ".join(w["active_guarded_constraints"]) if w else None
        for dimension in ("width", "length"):
            for key in ("centimeters", "activation_gamma_degrees", "signed_margin", "normalized_margin"):
                row[f"worst_{dimension}_{key}"] = w[f"worst_{dimension}"][key] if w else None
        rows.append(row)
        rounds = [("planned", cell["planned_runs"])]
        if cell["refinement"]:
            rounds.append(("refinement", cell["refinement"]["runs"]))
        for phase, runs in rounds:
            for run in runs:
                opt = run["optimization"]
                per_start.append({"design_setting": setting["id"], "design_delta_bound_degrees": setting["design_delta_bound_degrees"],
                                  "activation_half_width_degrees": cell["activation_half_width_degrees"],
                                  "phase": phase, "solve_round": run["solve_round"], "start_id": run["start_id"],
                                  "starting_guarded_feasible": run["starting_guarded_feasible"],
                                  "starting_original_grid_feasible": run["starting_original_grid_feasible"],
                                  "solver_success": opt["solver"]["success"], "solver_status": opt["solver"]["status"],
                                  "termination_message": opt["solver"]["message"],
                                  "solver_return_guarded_feasible": opt["solver_returned_point_feasible"],
                                  "best_guarded_numerically_feasible_area": run["best_guarded_numerically_feasible_area"],
                                  "distinct_search_evaluations": opt["search_evaluation_counts"]["distinct_design_evaluations"],
                                  "geometry_failures": opt["search_evaluation_counts"]["geometry_failures"],
                                  "search_seconds": opt["search_elapsed_seconds"]})
    for r in report["nominal_reference_window_assessments"]:
        if "dense_deployment" not in r:
            continue
        d = r["dense_deployment"]
        reference_rows.append({"source_family": r["source_family"], "activation_half_width_degrees": r["activation_half_width_degrees"],
                               "source_folded_footprint_cm2": 100 * r["source_folded_footprint"], "passed_original_spans": d["passed"],
                               "worst_width_cm": d["worst_width"]["centimeters"],
                               "worst_width_activation_gamma_degrees": d["worst_width"]["activation_gamma_degrees"],
                               "worst_length_cm": d["worst_length"]["centimeters"],
                               "worst_length_activation_gamma_degrees": d["worst_length"]["activation_gamma_degrees"]})
    for filename, data in (("summary.csv", rows), ("per_start_results.csv", per_start),
                           ("nominal_reference_windows.csv", reference_rows)):
        with (output_dir / filename).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    save_window_plot(report, output_dir / "deployment_window_study.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material-sweep", type=Path, default=MATERIAL_SWEEP)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/deployment_window_study"))
    args = parser.parse_args()
    report = run_study(args.material_sweep, progress=lambda m: print(m, flush=True))
    save_study(report, args.output_dir)
    print(f"Planned solves={report['planned_solve_count']}; refinement solves={report['refinement_solve_count']}")
    for cell in report["cells"]:
        w = cell["winner"]
        print(f"{cell['design_setting']['id']}, activation +/-{cell['activation_half_width_degrees']:g} deg: " +
              (f"{w['folded_footprint_cm2']:.6f} cm^2; design delta={w['chosen_design_delta_degrees']:.6f} deg; "
               f"worst width={w['worst_width']['centimeters']:.6f} cm, length={w['worst_length']['centimeters']:.6f} cm"
               if w else "MISSING VERIFIED WINNER"))
    print(f"Saved study to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
