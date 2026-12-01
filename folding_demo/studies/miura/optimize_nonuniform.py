"""One boundary-angle adjustment versus the re-evaluated uniform solver return."""

import argparse
from dataclasses import replace
import json
from pathlib import Path
import time

from folding_demo.adapter import MiuraDemo
from folding_demo.checks import validate_demo
from folding_demo.config import NonuniformMiuraConfig
from folding_demo.evaluate import evaluate_design
from folding_demo.optimize import optimize_design, save_outputs

UNIFORM_REPORT = Path("outputs/uniform_miura/report.json")


def optimize_nonuniform(config=None, uniform_report=UNIFORM_REPORT):
    """Read parameters, never saved measurements; rebuild a fair comparison seed."""
    setup_started = time.perf_counter()
    saved = json.loads(Path(uniform_report).read_text(encoding="utf-8"))
    if not saved["solver"]["success"]:
        raise ValueError("Uniform report does not contain a successful solver return; rerun folding_demo.optimize")
    p = saved["solver"]["returned_point"]["parameters"]
    initial = (p["a"], p["b"], p["alpha_radians"], 0.0)
    config = replace(config or NonuniformMiuraConfig(), initial=initial)
    baseline = evaluate_design(initial, config)
    if not baseline["geometry_valid"] or not baseline["numerically_feasible"]:
        raise ValueError(f"Re-evaluated uniform return is not a valid feasible baseline: {baseline}")
    baseline_path = validate_demo(MiuraDemo(*initial))
    setup_seconds = time.perf_counter() - setup_started
    report = optimize_design(config)
    report["setup_elapsed_seconds"] = setup_seconds
    report["uniform_baseline"] = {
        "source_report": str(Path(uniform_report).resolve()),
        "source_point": "solver.returned_point (not archived selection)",
        "evaluation": baseline, "path_validation": baseline_path,
        "additional_fresh_evaluations": 1, "additional_path_validations": 1,
    }
    selected = report["selected_feasible_candidate"]
    comparison = None
    if report["selected_independently_accepted"]:
        uniform_area = baseline["measurements"]["folded"]["projected_rectangle_area"]
        selected_area = selected["measurements"]["folded"]["projected_rectangle_area"]
        uniform_material = baseline["measurements"]["material_area"]
        selected_material = selected["measurements"]["material_area"]
        comparison = {
            "folded_area_difference": selected_area - uniform_area,
            "folded_area_reduction_fraction": 1 - selected_area / uniform_area,
            "material_area_difference": selected_material - uniform_material,
            "material_area_increase_fraction": selected_material / uniform_material - 1,
        }
    report["comparison_with_uniform"] = comparison
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uniform-report", type=Path, default=UNIFORM_REPORT)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/nonuniform_miura"))
    defaults = NonuniformMiuraConfig()
    parser.add_argument("--maxiter", type=int, default=defaults.maxiter)
    parser.add_argument("--ftol", type=float, default=defaults.ftol)
    parser.add_argument("--eps", type=float, default=defaults.eps)
    args = parser.parse_args()
    if not args.uniform_report.is_file():
        parser.error("Uniform report missing: first run conda run -n origami python -m folding_demo.optimize")
    config = NonuniformMiuraConfig(maxiter=args.maxiter, ftol=args.ftol, eps=args.eps)
    report = optimize_nonuniform(config, args.uniform_report)
    save_outputs(report, args.output_dir)
    print(f"Solver success: {report['solver']['success']} | {report['solver']['message']}")
    print(report["assessment"])
    for name, e in (("Uniform baseline", report["initial_design"]),
                    ("Selected nonuniform", report["selected_feasible_candidate"])):
        if e is None or not e["geometry_valid"]:
            print(f"{name}: no valid geometry")
            continue
        p, m = e["parameters"], e["measurements"]
        print(f"{name}: a={p['a']:.9f}, b={p['b']:.9f}, "
              f"alpha={p['alpha_degrees']:.9f} deg, delta={p['delta_degrees']:.9f} deg")
        print(f"  deployed={m['deployed']['projected_width']:.9f} x "
              f"{m['deployed']['projected_length']:.9f}, material={m['material_area']:.9f}, "
              f"folded footprint={m['folded']['projected_rectangle_area']:.9f}")
        f = m["flat_mesh_features"]
        print(f"  edges=[{f['minimum_edge_length']:.9f}, {f['maximum_edge_length']:.9f}], "
              f"acute corner angles=[{f['minimum_acute_corner_angle_degrees']:.6f}, "
              f"{f['maximum_acute_corner_angle_degrees']:.6f}] deg")
        print(f"  geometry valid={e['geometry_valid']}, numerically feasible={e['numerically_feasible']}, "
              f"max normalized violation={e['max_normalized_violation']:.3e}")
    print(f"Selected path validation: {report['selected_path_validation'] and report['selected_path_validation']['passed']}")
    print(f"Comparison: {report['comparison_with_uniform']}")
    print(f"Active constraints/bounds: {list(report['active_normalized_margins'])}")
    print("Collision status: not screened")
    print(f"Saved outputs to {args.output_dir.resolve()}")
    if (not report["solver"]["success"] or not report["solver_returned_point_feasible"]
            or not report["selected_independently_accepted"] or report["geometry_failures_prevented_progress"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
