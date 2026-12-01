"""Find verified sheet-area upper bounds for the 4×4 compact coverage regime."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import subprocess
import time

import numpy as np

from .deployed_coverage_study import missed_activation
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD
from folding_demo.evaluate import evaluate_design, parameters_vector
from .layout_coverage_study import (MIN_AREA, PACKAGE_CAP, SOBOL_COUNT,
                                    START_LIMIT, LOCAL_LIMIT, case_search, sample_layout)
from folding_demo.layout_search import promising_starts
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from .width_material_study import region

LAYOUT = (4, 4)
FAMILY = "nonuniform"
TARGETS = (.3795, .38, .3805)
REFERENCE_CAPS = (1085., 1086.875)
PREDICTION_CM2 = 1086.65
SEED = 73109
# A quadrilateral with edges <=2 units has area <=4 units squared by its
# two triangles. This ceiling (5 per panel) leaves the material limit inactive.
REDUNDANT_MATERIAL_CAP_CM2 = 100 * 5 * LAYOUT[0] * LAYOUT[1]
SOURCE = "outputs/layout_coverage_study/report.json"
SOURCE_COMMIT = "72524b1c9930aeab80d8da2d3d6ada8ce98e63c0"
OUTPUT_DIR = "outputs/material_threshold_study"


def load_reference():
    raw = (REPOSITORY_ROOT / SOURCE).read_bytes()
    if raw != subprocess.check_output(["git", "show", f"{SOURCE_COMMIT}:{SOURCE}"], cwd=REPOSITORY_ROOT):
        raise ValueError("Layout coverage report differs from its committed version")
    r = json.loads(raw)
    selected = [(c["cap_cm2"], c["task"], c["winner"]) for c in r["grid"] + r["refinement"]
                if tuple(c["layout"]) == LAYOUT and c["family"] == FAMILY and c["cap_cm2"] in REFERENCE_CAPS]
    if len(selected) != 4 or any(w is None for _, _, w in selected):
        raise ValueError("Expected four saved verified reference designs")
    return sorted(selected), {"commit": SOURCE_COMMIT, "path": SOURCE, "sha256": hashlib.sha256(raw).hexdigest()}


def inverse_search(coverage, angles=None):
    search = case_search(LAYOUT, FAMILY, REDUNDANT_MATERIAL_CAP_CM2, MIN_AREA, angles)
    search.objective_metric = "material_area"
    search.config = replace(search.config, min_coverage=coverage, max_folded_footprint=PACKAGE_CAP / 100)
    search.guarded = replace(search.guarded, min_coverage=coverage * (1 + RELATIVE_GUARD),
                             max_folded_footprint=PACKAGE_CAP / 100 * (1 - RELATIVE_GUARD))
    return search


def panel_margins(evaluation):
    """Convert all signed panel margins to cm or degrees, retaining their sign."""
    return {key: float(np.rad2deg(value)) if "_corner_" in key else 10 * value
            for key, value in evaluation["constraint_margins"].items() if key.startswith("panel_")}


def physical_margins(check, config, evaluation):
    dense = check["dense_deployment"]
    measured = evaluation["measurements"]
    return {"width_cm": 10 * (dense["worst_width"]["value"] - config.min_width),
            "length_cm": 10 * (dense["worst_length"]["value"] - config.min_length),
            "coverage_percentage_points": 100 * (dense["worst_coverage"]["value"] - config.min_coverage)
            if config.min_coverage is not None else None,
            "footprint_cm2": 100 * (config.max_folded_footprint - measured["folded"]["projected_rectangle_area"])
            if config.max_folded_footprint is not None else None,
            "material_ceiling_cm2": 100 * (config.max_material_area - measured["material_area"]),
            "panel_margins_cm_or_degrees": panel_margins(evaluation)}


def measured_design(search, check, winner=None):
    w = winner or search.winner(check, {"type": "reference"}, 1)
    x = parameters_vector(w["parameters"])
    guard = evaluate_design(x, search.guarded)
    dense = check["dense_deployment"]
    return {**w, "worst_coverage": dense["worst_coverage"], "a_over_b": x[0] / x[1],
            "geometry_regime": region(x),
            "original_physical_margins": physical_margins(check, search.config, check["original_evaluation"]),
            "guarded_physical_margins": physical_margins(check, search.guarded, guard),
            "coverage_margin_to_38_pp": 100 * (dense["worst_coverage"]["value"] - .38),
            "footprint_margin_to_120_cm2": PACKAGE_CAP - 100 * w["folded_footprint"]}


def replay(cap, task, saved):
    search = case_search(LAYOUT, FAMILY, cap, task)
    check = search.verify(parameters_vector(saved["parameters"]))
    design = measured_design(search, check) if check["passed"] else None
    return {"cap_cm2": cap, "task": task, "saved": saved, "verification": check, "design": design,
            "differences": {"folded_footprint_cm2": 100 * (design["folded_footprint"] - saved["folded_footprint"]),
                            "material_cm2": 100 * (design["material_area"] - saved["material_area"]),
                            "coverage_pp": 100 * (design["worst_coverage"]["value"] - saved["worst_coverage"]["value"]),
                            "a_over_b": design["a_over_b"] - saved["parameters"]["a"] / saved["parameters"]["b"]}
            if design else None}


def rank_samples(samples, cfg):
    out = []
    for s in samples:
        violation = max(s["base_violation"], 1 - s["search_t"] / cfg.min_coverage,
                        s["search_footprint"] / cfg.max_folded_footprint - 1)
        out.append({**s, "max_normalized_violation": violation,
                    "numerically_feasible": violation <= cfg.feasibility_tolerance})
    return out


def objective_discrepancy(returned_area, verified_start_area):
    """Return the material excess in cm² when a solver loses to a verified seed."""
    if returned_area is None or verified_start_area is None:
        return None
    excess = 100 * (returned_area - verified_start_area)
    return excess if excess > 1e-7 else None


def run_round(coverage, samples, transfers, angles=None):
    search = inverse_search(coverage, angles)
    ranked = rank_samples(samples, search.guarded)
    starts = {}
    for item in transfers:
        starts.setdefault(item["x"], item["source"])
    for s in promising_starts(ranked, START_LIMIT, search.guarded.bounds, area_key="material_area"):
        if len(starts) == START_LIMIT:
            break
        starts.setdefault(s["x"], "sobol")
    if len(starts) > START_LIMIT:
        raise ValueError("Warm starts exceed the common start budget")
    shared, pool, runs, verified_seeds = {}, [], [], {}
    for i, (x, source) in enumerate(starts.items(), 1):
        limit = (LOCAL_LIMIT - len(shared)) // (len(starts) + 1 - i)
        run = search.solve({"source": source, "x": x}, None, evaluation_budget=limit, shared_evaluations=shared)
        pool.extend((c["material_area"], parameters_vector(c["parameters"]), {"type": "slsqp_archive", "start_id": i})
                    for c in run["feasible_trace"])
        seed = evaluate_design(x, search.config)
        margins = {k: v for k, v in seed.get("constraint_margins", {}).items() if not k.startswith("panel_")}
        eligible = bool(seed["numerically_feasible"] and min(margins.values()) >= 0)
        check = search.verify(x) if eligible else None
        if check and check["passed"]:
            area = check["original_evaluation"]["measurements"]["material_area"]
            verified_seeds[i] = area
            pool.append((area, x, {"type": "verified_start", "start_id": i, "start_source": source}))
        returned = parameters_vector(run["returned_parameters"]) if run["returned_parameters"] else None
        result = shared.get(returned)
        if returned is not None and result is None:
            result = evaluate_design(returned, search.guarded)
        m = result["measurements"] if result and result["geometry_valid"] else None
        runs.append({k: v for k, v in run.items() if k != "feasible_trace"} |
                    {"start_id": i, "initial_a_over_b": x[0] / x[1], "initial_regime": region(x),
                     "original_grid_start_margins": margins, "start_check_id": check["check_id"] if check else None,
                     "start_verified": i in verified_seeds, "verified_start_material": verified_seeds.get(i),
                     "returned_material": m["material_area"] if m else None,
                     "returned_footprint": m["folded"]["projected_rectangle_area"] if m else None,
                     "returned_grid_coverage": min(s["coverage"] for s in m["deployment_samples"]) if m else None,
                     "returned_regime": region(returned) if m else None,
                     "returned_a_over_b": returned[0] / returned[1] if m else None,
                     "best_guarded_material_in_run": min((c["material_area"] for c in run["feasible_trace"]), default=None)})
    if angles is None:
        pool.extend((s["material_area"], s["x"], {"type": "scaled_sobol", "sample": s["sample"]})
                    for s in ranked if s["numerically_feasible"])
    best_start = min(verified_seeds.values(), default=None)
    for run in runs:
        run["excess_to_own_verified_start_cm2"] = objective_discrepancy(run["returned_material"], run["verified_start_material"])
        run["excess_to_best_verified_start_cm2"] = objective_discrepancy(run["returned_material"], best_start)
    w, attempts = search.rank_pool(pool)
    if w:
        check = search.checks[parameters_vector(w["parameters"])]
        w = measured_design(search, check, w)
    return {"winner": w, "runs": runs, "attempts": attempts, "checks": list(search.checks.values()),
            "best_verified_start_material": best_start, "geometry_evaluations": len(shared),
            "solve_angles_radians": search.config.deployment_gammas,
            "off_grid_trigger": missed_activation(search.checks.values(), search.config.deployment_gammas)}


def solve_target(coverage, samples, transfers):
    first = run_round(coverage, samples, transfers)
    rounds = [first]
    if first["off_grid_trigger"]:
        trigger = first["off_grid_trigger"]
        angles = tuple(sorted((*first["solve_angles_radians"], trigger["activation_gamma_radians"])))
        candidate = next(c for c in first["checks"] if
                         (c["dense_deployment"] or {}).get("worst_coverage") == trigger)
        rounds.append(run_round(coverage, samples, [*transfers, {"source": "off_grid_candidate",
                                "x": parameters_vector(candidate["parameters"])}], angles))
    passed = [{**r["winner"], "round": i} for i, r in enumerate(rounds) if r["winner"]]
    w = min(passed, key=lambda v: v["material_area"], default=None)
    print(f"{100*coverage:.2f}%: {100*w['material_area']:.6f} cm²" if w else f"{100*coverage:.2f}%: unresolved", flush=True)
    return {"coverage_requirement": coverage, "winner": w, "rounds": rounds}


def sensitivity(cases):
    areas = [100 * c["winner"]["material_area"] if c["winner"] else None for c in cases]
    a, b, c = areas
    return {"lower_side_cm2_per_0_01_pp": (b - a) / 5 if a is not None and b is not None else None,
            "upper_side_cm2_per_0_01_pp": (c - b) / 5 if b is not None and c is not None else None,
            "verified_area_minus_interpolation_cm2": b - PREDICTION_CM2 if b is not None else None}


def run_study(workers):
    started = time.perf_counter()
    saved, source = load_reference()
    with ProcessPoolExecutor(max_workers=workers) as executor:
        reference_jobs = [executor.submit(replay, *r) for r in saved]
        sampling_job = executor.submit(sample_layout, LAYOUT, FAMILY, SEED)
        references = [job.result() for job in reference_jobs]
        for row in references:
            print(f"Rebuilt {row['cap_cm2']:g} cm² {row['task']}: "
                  f"{'verified' if row['design'] else 'unresolved'}", flush=True)
        samples, sampling = sampling_job.result()
        transfers = [{"x": parameters_vector(r["saved"]["parameters"]),
                      "source": f"saved_{r['cap_cm2']:g}_{r['task']}"} for r in references]
        jobs = [executor.submit(solve_target, c, samples, transfers) for c in TARGETS]
        cases = [job.result() for job in jobs]

    # Retain a stronger target's independently verified witness if a weaker
    # target's local searches returned a worse upper bound.
    for i in range(len(cases)-2, -1, -1):
        weaker, stronger = cases[i], cases[i+1]["winner"]
        if stronger and (not weaker["winner"] or stronger["material_area"] < weaker["winner"]["material_area"]):
            search = inverse_search(weaker["coverage_requirement"])
            check = search.verify(parameters_vector(stronger["parameters"]))
            weaker["stronger_target_cross_check"] = check
            if check["passed"]:
                measured = measured_design(search, check)
                weaker.update(retained_stronger_target_witness=True, winner=measured)
    for case in cases:
        feasible_seeds = [r["best_verified_start_material"] for r in case["rounds"]
                          if r["best_verified_start_material"] is not None]
        if feasible_seeds:
            assert case["winner"] and case["winner"]["material_area"] <= min(feasible_seeds) + 1e-12

    return {"source": source, "layout": LAYOUT, "family": FAMILY,
            "budget": {"sobol_reference_shapes": SOBOL_COUNT, "maximum_starts_per_round": START_LIMIT,
                       "new_local_geometry_evaluations_per_round": LOCAL_LIMIT},
            "sampling": sampling, "references": references, "cases": cases,
            "redundant_material_ceiling_cm2": REDUNDANT_MATERIAL_CAP_CM2,
            "interpolation_prediction_cm2": PREDICTION_CM2, "sensitivity": sensitivity(cases),
            "elapsed_seconds": time.perf_counter() - started}


def main():

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--output-dir", type=Path, default=Path(OUTPUT_DIR))
    args = parser.parse_args()
    protect_inputs(args.output_dir, ("reproduce.txt", "report.json", "designs.csv", "per_start_results.csv",
                                    "mechanism.png"), (REPOSITORY_ROOT / SOURCE,))
    report = run_study(args.workers)
    from .material_threshold_outputs import save_outputs
    save_outputs(report, args.output_dir)
    print(f"Saved study to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
