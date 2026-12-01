"""Matched geometry-evaluation budget: nonuniform SLSQP vs uniform random search."""

import argparse
import csv
from dataclasses import replace
import hashlib
import json
from math import comb
from pathlib import Path
import time

import numpy as np

from folding_demo.checks import validate_demo
from folding_demo.collisions import RELATIVE_TOLERANCE, ROUNDOFF_RELATIVE, SENSITIVITY_FACTOR
from folding_demo.config import NonuniformMiuraConfig
from folding_demo.evaluate import build_model, evaluate_design, parameters_vector
from folding_demo.geometry import GeometryError
from folding_demo.optimize import EvaluationCache
from .optimize_nonuniform import UNIFORM_REPORT, optimize_nonuniform
from folding_demo.screen_collisions import GAMMAS, RECHECK_OFFSET, screen_model

SEEDS = tuple(range(20))


def random_search(config, budget, seed):
    """The common start costs one attempt; invalid/infeasible draws cost one too."""
    if not isinstance(budget, int) or budget < 1:
        raise ValueError("Budget must be a positive integer")
    started = time.perf_counter()
    rng = np.random.default_rng(seed)
    low, high = np.asarray(config.bounds, dtype=np.float64).T
    cache = EvaluationCache(config)
    cache(config.initial)
    draws = 0
    while len(cache.cache) < budget:
        cache(rng.uniform(low, high))
        draws += 1
    return {"method": "uniform_random", "seed": int(seed),
            "search": {"budget": budget, "counts": cache.counts(), "trace": cache.trace,
                       "random_draws": draws, "duplicate_draws": draws - (budget - 1),
                       "elapsed_seconds": time.perf_counter() - started},
            "solver": None}


def collision_screen_passed(screen, panel_count=16, *, expected_states=len(GAMMAS)):
    """Identical strict sampled-screen acceptance for baseline and both methods."""
    return (screen["status"] == "no_flagged_events_at_sampled_states"
            and screen["states_requested"] == expected_states
            and screen["states_pair_checks_complete"] == expected_states
            and screen["states_successfully_checked_conclusively"] == expected_states
            and screen["total_pair_checks"] == expected_states * comb(panel_count, 2)
            and not screen["has_inconclusive_checks"]
            and not screen["has_confirmed_collision"] and not screen["has_unexpected_contact"])


def verify_candidate(x, config):
    """Rebuild outside the search cache, check the path, then screen all 361 states."""
    started = time.perf_counter()
    fresh = evaluate_design(x, config)
    result = {"passed": False, "reason": None, "evaluation": fresh,
              "path_validation": None, "collision_screen": None,
              "attempted": {"geometry": True, "path": False, "collision": False},
              "times": {"geometry_seconds": time.perf_counter() - started,
                        "path_seconds": 0.0, "collision_seconds": 0.0}}
    if not fresh["geometry_valid"] or not fresh["numerically_feasible"]:
        result["reason"] = fresh["failure_reason"] or "Numerical requirements/bounds failed on fresh evaluation"
    else:
        path_started = time.perf_counter()
        result["attempted"]["path"] = True
        try:
            model = build_model(x, config)
            result["path_validation"] = validate_demo(model)
        except GeometryError as error:
            result["reason"] = f"Independent path validation: {error}"
        result["times"]["path_seconds"] = time.perf_counter() - path_started
        if result["reason"] is None:
            collision_started = time.perf_counter()
            result["attempted"]["collision"] = True
            try:
                screen = screen_model(model)
                result["passed"] = collision_screen_passed(screen, len(model.faces))
                # Keep counts, failures, and every flagged event/recheck. Omit the
                # repetitive 361 per-state records from this comparison report.
                result["collision_screen"] = {k: v for k, v in screen.items() if k != "states"}
                if not result["passed"]:
                    result["reason"] = f"Sampled collision screen: {screen['status']}"
            except GeometryError as error:
                result["reason"] = f"Sampled collision screen: {error}"
            result["times"]["collision_seconds"] = time.perf_counter() - collision_started
    result["elapsed_seconds"] = time.perf_counter() - started
    return result


def select_screened_candidate(trace, config, progress=None):
    """Stable area ranking; stop at the first independently passing candidate."""
    started = time.perf_counter()
    ranked = sorted((r for r in trace if r["numerically_feasible"]),
                    key=lambda r: (r["folded_footprint"], r["evaluation_index"]))
    attempts, selected = [], None
    for rank, candidate in enumerate(ranked, start=1):
        if progress:
            progress(rank, len(ranked), candidate)
        check = verify_candidate(parameters_vector(candidate["parameters"]), config)
        check.update(rank=rank, search_evaluation_index=candidate["evaluation_index"],
                     search_folded_footprint=candidate["folded_footprint"])
        attempts.append(check)
        if check["passed"]:
            e = check["evaluation"]
            selected = {"parameters": e["parameters"],
                        "folded_footprint": e["measurements"]["folded"]["projected_rectangle_area"],
                        "material_area": e["measurements"]["material_area"],
                        "max_normalized_violation": e["max_normalized_violation"],
                        "geometry_valid": e["geometry_valid"], "path_validation_passed": True,
                        "collision_status": check["collision_screen"]["status"],
                        "rank": rank, "search_evaluation_index": candidate["evaluation_index"]}
            break
    return {"status": "passing_candidate_found" if selected else "no_passing_candidate",
            "selected_candidate": selected, "candidate_checks": attempts,
            "counts": {"fresh_design_evaluations": len(attempts),
                       "path_validations": sum(c.get("attempted", {}).get("path", c["path_validation"] is not None)
                                               for c in attempts),
                       "collision_screens": sum(c.get("attempted", {}).get("collision", c["collision_screen"] is not None)
                                                for c in attempts)},
            "elapsed_seconds": time.perf_counter() - started}


def summarize_results(baseline, slsqp, random_trials):
    """Missing passing candidates are counted explicitly, never replaced by a seed."""
    base_area = baseline["evaluation"]["measurements"]["folded"]["projected_rectangle_area"]
    sq = slsqp["verification"]["selected_candidate"]
    passing = [r for r in random_trials if r["verification"]["selected_candidate"] is not None]
    areas = [r["verification"]["selected_candidate"]["folded_footprint"] for r in passing]
    best = min(passing, key=lambda r: r["verification"]["selected_candidate"]["folded_footprint"]) if passing else None
    return {
        "optimized_uniform_folded_footprint": base_area,
        "slsqp_screened_folded_footprint": sq["folded_footprint"] if sq else None,
        "random_screened_median_among_passing_trials": float(np.median(areas)) if areas else None,
        "random_screened_best": min(areas) if areas else None,
        "random_best_seed": best["seed"] if best else None,
        "random_trials": len(random_trials), "random_trials_with_passing_candidate": len(passing),
        "random_trials_without_passing_candidate": [r["seed"] for r in random_trials
                                                    if r["verification"]["selected_candidate"] is None],
        "random_trials_improving_uniform": sum(a < base_area for a in areas),
        "random_trials_within_0_1_percent_of_slsqp_or_better": sum(
            a <= 1.001 * sq["folded_footprint"] for a in areas) if sq else None,
        "relative_comparison_threshold": 0.001,
    }


def run_benchmark(uniform_report=UNIFORM_REPORT, progress=None):
    """One default nonuniform SLSQP solve; all random trials match its actual N."""
    started = time.perf_counter()
    paths = [Path(uniform_report), Path("outputs/nonuniform_miura/report.json"),
             Path("outputs/collision_screen/report.json")]
    originals = {p.resolve(): p.read_bytes() for p in paths if p.is_file()}
    if progress:
        progress("Running the default nonuniform SLSQP solve once")
    optimized = optimize_nonuniform(uniform_report=uniform_report)
    config = replace(NonuniformMiuraConfig(), initial=tuple(optimized["configuration"]["initial"]))
    budget = optimized["search_evaluation_counts"]["distinct_design_evaluations"]
    slsqp = {"method": "SLSQP", "seed": None,
             "search": {"budget": budget, "counts": optimized["search_evaluation_counts"],
                        "trace": optimized["evaluation_trace"],
                        "elapsed_seconds": optimized["search_elapsed_seconds"]},
             "solver": optimized["solver"],
             "runner_final_verification": {
                 "elapsed_seconds": optimized["verification_elapsed_seconds"],
                 "fresh_design_evaluations": optimized["evaluation_counts"]["independent_selected_evaluations"],
                 "path_validations": optimized["evaluation_counts"]["independent_selected_path_validations"],
                 "solver_return_rebuilds": optimized["evaluation_counts"]["independent_solver_return_evaluations"]}}
    if budget != len(slsqp["search"]["trace"]):
        raise RuntimeError("Search budget and distinct evaluation trace disagree")
    if progress:
        progress(f"SLSQP used N={budget} distinct attempts; screening the optimized uniform baseline")
    baseline = verify_candidate(config.initial, config)

    def verify_run(run, label):
        run["verification"] = select_screened_candidate(
            run["search"]["trace"], config,
            progress=(lambda rank, total, c: progress(
                f"{label}: screening candidate {rank}/{total}, area={c['folded_footprint']:.9f}"))
            if progress else None)
        if progress:
            choice = run["verification"]["selected_candidate"]
            progress(f"{label}: " + (f"passed, area={choice['folded_footprint']:.9f}" if choice else "no passing candidate"))

    verify_run(slsqp, "SLSQP")
    random_trials = []
    for seed in SEEDS:
        trial = random_search(config, budget, seed)
        verify_run(trial, f"Random seed {seed}")
        random_trials.append(trial)
    sources = [{"path": str(p), "sha256": hashlib.sha256(raw).hexdigest(),
                "input_unchanged": p.read_bytes() == raw,
                "role": "uniform starting parameters" if p == Path(uniform_report).resolve()
                else "provenance only; saved optimization/screen outcomes are not reused"}
               for p, raw in originals.items()]
    return {
        "experiment": "matched-budget SLSQP versus uniform random sampling at material cap 16",
        "configuration": config.to_dict(), "runtime": optimized["runtime"],
        "upstream_commit": optimized["upstream_commit"], "source_reports": sources,
        "seeds": list(SEEDS), "budget_per_run": budget,
        "budget_rule": "distinct exact float64 parameter keys per run, including start, probes, invalid and infeasible attempts; setup and verification excluded",
        "selection_rule": "rank search-feasible designs by area; freshly evaluate, validate 19-state path and screen 361 states; accept first with no flagged/inconclusive screen events",
        "screen_settings": {"states": len(GAMMAS), "gamma_radians": GAMMAS.tolist(),
                            "panel_pairs_per_state": 120, "relative_tolerance": RELATIVE_TOLERANCE,
                            "sensitivity_factor": SENSITIVITY_FACTOR,
                            "roundoff_relative": ROUNDOFF_RELATIVE, "nearby_offset_radians": RECHECK_OFFSET},
        "setup": {"uniform_loader_elapsed_seconds": optimized["setup_elapsed_seconds"],
                  "uniform_loader_geometry_evaluations": 1, "uniform_loader_path_validations": 1,
                  "baseline_verification": baseline,
                  "elapsed_seconds": optimized["setup_elapsed_seconds"] + baseline["elapsed_seconds"]},
        "slsqp": slsqp, "random_trials": random_trials,
        "summary": summarize_results(baseline, slsqp, random_trials),
        "elapsed_seconds_excluding_export": time.perf_counter() - started,
        "scope": "single uniform start, current four-variable box and material cap 16; local/seeded empirical comparison, sampled zero-thickness collision checks only",
    }


def save_benchmark(report, output_dir):
    from .benchmark_plot import save_search_trace
    from folding_demo.output_paths import protect_inputs

    output_dir = Path(output_dir)
    protect_inputs(output_dir, ("report.json", "search_trace.csv", "screened_results.csv", "search_trace.png"),
                   tuple(s["path"] for s in report["source_reports"]))
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    runs = [report["slsqp"], *report["random_trials"]]
    with (output_dir / "search_trace.csv").open("w", newline="", encoding="utf-8") as stream:
        rows = [{"method": r["method"], "seed": r["seed"], **e} for r in runs for e in r["search"]["trace"]]
        fields = [k for k in rows[0] if k != "parameters"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows({k: row[k] for k in fields} for row in rows)
    with (output_dir / "screened_results.csv").open("w", newline="", encoding="utf-8") as stream:
        rows = []
        for run in runs:
            selected = run["verification"]["selected_candidate"]
            rows.append({"method": run["method"], "seed": run["seed"],
                         "distinct_search_evaluations": run["search"]["counts"]["distinct_design_evaluations"],
                         "numerically_feasible": run["search"]["counts"]["numerically_feasible"],
                         "geometry_failures": run["search"]["counts"]["geometry_failures"],
                         "solver_success": run["solver"]["success"] if run["solver"] else None,
                         "passing_candidate": selected is not None,
                         "folded_footprint": selected["folded_footprint"] if selected else None,
                         "material_area": selected["material_area"] if selected else None,
                         "collision_status": selected["collision_status"] if selected else None,
                         "search_seconds": run["search"]["elapsed_seconds"],
                         "verification_seconds": run["verification"]["elapsed_seconds"]})
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    save_search_trace(report, output_dir / "search_trace.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uniform-report", type=Path, default=UNIFORM_REPORT)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/benchmark"))
    args = parser.parse_args()
    report = run_benchmark(args.uniform_report, progress=lambda message: print(message, flush=True))
    save_benchmark(report, args.output_dir)
    print(json.dumps(report["summary"], indent=2))
    print(f"Saved benchmark to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
