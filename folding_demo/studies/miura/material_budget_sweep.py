"""Paired five-start uniform/nonuniform SLSQP sweep over five sheet-area caps."""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from .benchmark import select_screened_candidate
from folding_demo.config import NonuniformMiuraConfig, UniformMiuraConfig
from folding_demo.evaluate import evaluate_design, parameters_dict
from folding_demo.optimize import optimize_design
from .optimize_nonuniform import UNIFORM_REPORT

CAP_TAIL = (10.75, 11.0, 11.5, 16.0)
FAMILIES = ("uniform", "nonuniform")
BENCHMARK_REPORT = Path("outputs/benchmark/report.json")
REQUIREMENTS = ("deployed_width", "deployed_length", "material_area")


def predetermined_starts(base):
    """Construct once; no continuation or cap-dependent start repair."""
    a, b, alpha = base
    five_degrees = float(np.deg2rad(5))
    values = (base, (1.0, 1.0, float(np.pi / 3)), (a, b, alpha - five_degrees),
              (a, b, alpha + five_degrees), (1.10 * a, 0.90 * b, alpha))
    labels = ("saved uniform solver return", "original unit demo", "alpha minus 5 degrees",
              "alpha plus 5 degrees", "a times 1.10, b times 0.90")
    return [{"start_id": i, "label": label, "uniform_parameters": parameters_dict(x)}
            for i, (label, x) in enumerate(zip(labels, values), start=1)]


def config_for(family, cap, start):
    p = start["uniform_parameters"]
    x = (p["a"], p["b"], p["alpha_radians"])
    if family == "uniform":
        return UniformMiuraConfig(initial=x, max_material_area=cap, enforce_panel_limits=True)
    if family == "nonuniform":
        return NonuniformMiuraConfig(initial=x + (0.0,), max_material_area=cap)
    raise ValueError(f"Unknown family: {family}")


def active_constraints(e, tolerance):
    """Detailed normalized activity plus readable groups for repeated panel limits."""
    active = {k: v for k, v in {**e["normalized_constraints"], **e["normalized_bound_margins"]}.items()
              if abs(v) <= tolerance}
    bindings = [k for k in active if not k.startswith("panel_")]
    groups = Counter(f"panel_{k.split('_')[2]}_{k.rsplit('_', 1)[-1]}"
                     for k in active if k.startswith("panel_"))
    bindings.extend(f"{k} ({n} panel incidences)" for k, n in sorted(groups.items()))
    return active, bindings


def measurement_summary(evaluation, cap, tolerance):
    """Keep signed raw margins; active means within the normalized tolerance."""
    if evaluation is None or not evaluation["geometry_valid"]:
        return None
    e, m = evaluation, evaluation["measurements"]
    active, bindings = active_constraints(e, tolerance)
    width, length = m["deployed"]["projected_width"], m["deployed"]["projected_length"]
    return {"parameters": e["parameters"], "folded_footprint": m["folded"]["projected_rectangle_area"],
            "material_area": m["material_area"], "material_cap": cap,
            "cap_slack": e["constraint_margins"]["material_area"],
            "deployed_width": width, "deployed_length": length,
            "physical_requirement_margins": {k: e["constraint_margins"][k] for k in REQUIREMENTS},
            "normalized_requirement_margins": {k: e["normalized_constraints"][k] for k in REQUIREMENTS},
            "requirement_shortfalls": {k: max(0.0, -e["constraint_margins"][k]) for k in REQUIREMENTS},
            "max_normalized_violation": e["max_normalized_violation"],
            "numerically_feasible": e["numerically_feasible"],
            "cap_binding_within_tolerance": "material_area" in active,
            "binding_constraints": bindings, "active_normalized_margins": active,
            "flat_feature_extrema": {k: v for k, v in m["flat_mesh_features"].items()
                                     if k.startswith(("minimum_", "maximum_"))}}


def pool_candidates(runs):
    """Preserve every search-feasible candidate and its start/evaluation origin."""
    pool = []
    for run in runs:
        for row in run["optimization"]["evaluation_trace"]:
            if row["numerically_feasible"]:
                pool.append({**row, "evaluation_index": len(pool) + 1,
                             "start_id": run["start_id"], "start_evaluation_index": row["evaluation_index"]})
    return pool


def verify_pool(runs, config, progress=None):
    pool = pool_candidates(runs)
    verification = select_screened_candidate(pool, config, progress=progress)

    def add_origin(record):
        index = record.pop("search_evaluation_index")
        source = pool[index - 1]
        record.update(pooled_candidate_index=index, start_id=source["start_id"],
                      start_evaluation_index=source["start_evaluation_index"])

    for check in verification["candidate_checks"]:
        add_origin(check)
    winner = verification["selected_candidate"]
    if winner is not None:
        add_origin(winner)
        fresh = verification["candidate_checks"][-1]["evaluation"]
        winner.update(measurement_summary(fresh, config.max_material_area, config.feasibility_tolerance))
        origin = next(r for r in runs if r["start_id"] == winner["start_id"])
        winner["winning_start_solver_success"] = origin["optimization"]["solver"]["success"]
        winner["winning_start_solver_return_feasible"] = origin["optimization"]["solver_returned_point_feasible"]
    return {"pool_size": len(pool), "pool_unique_parameter_count": len({
                tuple(c["parameters"][name] for name in config.to_dict()["variable_order"]) for c in pool}),
            "status": "screened_winner_found" if winner else "missing_screened_winner",
            "winner": winner, "verification": verification,
            "rejected_candidate_count": sum(not c["passed"] for c in verification["candidate_checks"])}


def compare_with_benchmark(results, benchmark, starts):
    cap16 = next(r for r in results if r["material_cap"] == 16.0)
    uniform = cap16["families"]["uniform"]["winner"]
    nonuniform = cap16["families"]["nonuniform"]["winner"]
    reference = benchmark["slsqp"]["verification"]["selected_candidate"]
    first_run = cap16["families"]["nonuniform"]["runs"][0]
    first = first_run["optimization"]["selected_feasible_candidate"]
    first_area = first["measurements"]["folded"]["projected_rectangle_area"] if first and first["geometry_valid"] else None
    p = starts[0]["uniform_parameters"]
    return {"benchmark_material_cap": benchmark["configuration"]["max_material_area"],
            "benchmark_uniform_footprint": benchmark["summary"]["optimized_uniform_folded_footprint"],
            "benchmark_nonuniform_selected": reference,
            "paired_start_1_matches_benchmark": list(benchmark["configuration"]["initial"]) ==
            [p["a"], p["b"], p["alpha_radians"], 0.0],
            "sweep_nonuniform_start_1_best_numerical_area": first_area,
            "sweep_nonuniform_start_1_search_evaluations": first_run["optimization"]["search_evaluation_counts"]["distinct_design_evaluations"],
            "start_1_reproduces_benchmark_selected_parameters": bool(
                first and reference and first["parameters"] == reference["parameters"]),
            "uniform_area_difference_from_benchmark": uniform["folded_footprint"] -
            benchmark["summary"]["optimized_uniform_folded_footprint"] if uniform else None,
            "nonuniform_area_difference_from_benchmark": nonuniform["folded_footprint"] -
            reference["folded_footprint"] if nonuniform and reference else None,
            "sweep_cap16_winning_nonuniform_start": nonuniform["start_id"] if nonuniform else None,
            "sweep_cap16_reduction_percent": cap16["nonuniform_reduction_percent"],
            "benchmark_reduction_percent": 100 * (1 - benchmark["summary"]["slsqp_screened_folded_footprint"] /
            benchmark["summary"]["optimized_uniform_folded_footprint"])
            if benchmark["summary"]["slsqp_screened_folded_footprint"] is not None else None}


def run_sweep(uniform_report=UNIFORM_REPORT, benchmark_report=BENCHMARK_REPORT, progress=None):
    started = time.perf_counter()
    paths = (Path(uniform_report), Path(benchmark_report))
    originals = {p.resolve(): p.read_bytes() for p in paths}
    saved, benchmark = (json.loads(originals[p.resolve()]) for p in paths)
    if not saved["solver"]["success"]:
        raise ValueError("The saved uniform input must contain a successful solver return")
    p = saved["solver"]["returned_point"]["parameters"]
    base = (p["a"], p["b"], p["alpha_radians"])
    baseline = evaluate_design(base, UniformMiuraConfig(enforce_panel_limits=True))
    if not baseline["geometry_valid"] or not baseline["numerically_feasible"]:
        raise ValueError("The re-evaluated uniform input is not a valid feasible baseline")
    caps = (baseline["measurements"]["material_area"], *CAP_TAIL)
    if not all(a < b for a, b in zip(caps, caps[1:])):
        raise ValueError("The computed first material cap must be below the fixed remaining caps")
    starts, results = predetermined_starts(base), []
    if progress:
        progress(f"Computed first cap without rounding: {caps[0]!r}")
    for cap in caps:
        result = {"material_cap": cap, "families": {}}
        for family in FAMILIES:
            runs = []
            for start in starts:
                config = config_for(family, cap, start)
                optimized = optimize_design(config)
                initial = optimized["initial_design"]
                run = {"start_id": start["start_id"], "start_label": start["label"],
                       "start_geometry_valid": initial["geometry_valid"],
                       "start_numerically_feasible": initial["numerically_feasible"],
                       "has_numerically_feasible_design": bool(optimized["feasible_archive"]),
                       "best_numerical_measurements": measurement_summary(
                           optimized["selected_feasible_candidate"], cap, config.feasibility_tolerance),
                       "optimization": optimized}
                runs.append(run)
                if progress:
                    progress(f"cap={cap:.12g} {family} start {start['start_id']}: "
                             f"initial feasible={run['start_numerically_feasible']}, "
                             f"solver success={optimized['solver']['success']}, "
                             f"feasible archive={run['has_numerically_feasible_design']}")
            config = config_for(family, cap, starts[0])
            callback = (lambda rank, count, c: progress(
                f"cap={cap:.12g} {family}: screening pooled candidate {rank}/{count}, "
                f"area={c['folded_footprint']:.12g}, start={c['start_id']}")) if progress else None
            screened = verify_pool(runs, config, callback)
            result["families"][family] = {"runs": runs, **screened}
        u, n = (result["families"][f]["winner"] for f in FAMILIES)
        result["nonuniform_reduction_percent"] = 100 * (1 - n["folded_footprint"] / u["folded_footprint"]) if u and n else None
        results.append(result)
    sources = [{"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(),
                "input_unchanged": path.read_bytes() == raw} for path, raw in originals.items()]
    return {"experiment": "five material caps, two families, five fixed paired starts; 50 SLSQP solves",
            "source_reports": sources, "runtime": optimized["runtime"], "upstream_commit": optimized["upstream_commit"],
            "material_caps": list(caps), "starts": starts, "setup_uniform_evaluation": baseline,
            "settings_by_family": {f: config_for(f, caps[0], starts[0]).to_dict() for f in FAMILIES},
            "initialization_rule": "five predetermined starts reused unchanged at every cap; nonuniform delta starts at zero; no continuation or feasibility repair",
            "pool_rule": "all search-feasible candidates from all five starts, with duplicates/origins retained; rank by area then pooled insertion index",
            "verification_rule": "same fresh evaluation, 19-state path and 361-state/120-pair collision acceptance as benchmark",
            "binding_rule": "absolute normalized margin <= feasibility_tolerance (1e-6), with raw signed margins preserved",
            "normalization_rule": "objective divided by each start's initial footprint; paired families use identical normalization, unchanged across caps",
            "results": results, "benchmark_comparison": compare_with_benchmark(results, benchmark, starts),
            "solve_count": sum(len(g["runs"]) for r in results for g in r["families"].values()),
            "elapsed_seconds_excluding_export": time.perf_counter() - started,
            "scope": "fixed starts and sampled zero-thickness collision checks; no global optimum or continuous-path/layer-order certificate"}


def save_sweep(report, output_dir):
    from .material_budget_plot import save_sweep_plot
    from folding_demo.output_paths import protect_inputs

    output_dir = Path(output_dir)
    protect_inputs(output_dir, ("report.json", "summary.csv", "per_start_summary.csv", "material_budget_sweep.png"),
                   tuple(s["path"] for s in report["source_reports"]))
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    rows, starts = [], []
    for result in report["results"]:
        row = {"material_cap": result["material_cap"], "nonuniform_reduction_percent": result["nonuniform_reduction_percent"]}
        for family in FAMILIES:
            group = result["families"][family]
            winner = group["winner"]
            row[f"{family}_status"] = group["status"]
            for key in ("folded_footprint", "material_area", "cap_slack", "deployed_width", "deployed_length",
                        "max_normalized_violation", "start_id", "cap_binding_within_tolerance", "collision_status"):
                row[f"{family}_{key}"] = winner[key] if winner else None
            row[f"{family}_binding_constraints"] = "; ".join(winner["binding_constraints"]) if winner else None
            for run in group["runs"]:
                opt, best = run["optimization"], run["best_numerical_measurements"]
                starts.append({"material_cap": result["material_cap"], "family": family,
                               "start_id": run["start_id"], "start_label": run["start_label"],
                               "start_geometry_valid": run["start_geometry_valid"],
                               "start_feasible": run["start_numerically_feasible"],
                               "initial_max_normalized_violation": opt["initial_design"]["max_normalized_violation"],
                               "solver_success": opt["solver"]["success"], "solver_status": opt["solver"]["status"],
                               "termination_message": opt["solver"]["message"],
                               "solver_return_feasible": opt["solver_returned_point_feasible"],
                               "has_numerically_feasible_design": run["has_numerically_feasible_design"],
                               "feasible_search_designs": opt["search_evaluation_counts"]["numerically_feasible"],
                               "distinct_search_evaluations": opt["search_evaluation_counts"]["distinct_design_evaluations"],
                               "geometry_failures": opt["search_evaluation_counts"]["geometry_failures"],
                               "best_numerical_footprint": best["folded_footprint"] if best else None,
                               "best_numerical_material_area": best["material_area"] if best else None,
                               "best_numerical_cap_slack": best["cap_slack"] if best else None,
                               "best_numerical_deployed_width": best["deployed_width"] if best else None,
                               "best_numerical_deployed_length": best["deployed_length"] if best else None,
                               "best_numerical_max_violation": best["max_normalized_violation"] if best else None,
                               "search_seconds": opt["search_elapsed_seconds"],
                               "optimizer_final_verification_seconds": opt["verification_elapsed_seconds"]})
        rows.append(row)
    for filename, data in (("summary.csv", rows), ("per_start_summary.csv", starts)):
        with (output_dir / filename).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    save_sweep_plot(report, output_dir / "material_budget_sweep.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uniform-report", type=Path, default=UNIFORM_REPORT)
    parser.add_argument("--benchmark-report", type=Path, default=BENCHMARK_REPORT)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/material_budget_sweep"))
    args = parser.parse_args()
    report = run_sweep(args.uniform_report, args.benchmark_report, progress=lambda m: print(m, flush=True))
    save_sweep(report, args.output_dir)
    for r in report["results"]:
        print(f"cap={r['material_cap']!r}, reduction={r['nonuniform_reduction_percent']}%")
        for family in FAMILIES:
            w = r["families"][family]["winner"]
            print(f"  {family}: " + (f"area={w['folded_footprint']:.12g}, sheet={w['material_area']:.12g}, "
                  f"slack={w['cap_slack']:.3e}, start={w['start_id']}, active={w['binding_constraints']}" if w else "MISSING WINNER"))
    print(f"Saved sweep to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
