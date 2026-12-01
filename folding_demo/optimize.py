"""Optimize and independently validate a uniform 4x4 Miura baseline."""

import argparse
import csv
import importlib.metadata
import json
from pathlib import Path
import platform
import time

import numpy as np
from scipy.optimize import minimize

from .adapter import UPSTREAM_COMMIT
from .checks import validate_demo
from .config import UniformMiuraConfig
from .evaluate import build_model, evaluate_design, model_from_parameters, parameters_dict, parameters_vector
from .geometry import GeometryError

FAILURE_OBJECTIVE = 1e6
FAILURE_CONSTRAINT = -1e3


class EvaluationLimit(Exception):
    """A search requested a new geometry after spending its budget."""


class EvaluationCache:
    """Exact float64 keys preserve every finite-difference perturbation."""

    def __init__(self, config, shared_evaluations=None, limit=None):
        self.config = config
        self.cache = {}
        self.archive = []
        self.failures = []
        self.requests = 0
        self.trace = []
        self.shared = shared_evaluations if shared_evaluations is not None else {}
        self.limit = limit
        self.new_evaluations = 0

    def __call__(self, x):
        self.requests += 1
        key = tuple(np.asarray(x, dtype=np.float64))  # Never round these keys.
        if key not in self.cache:
            if key not in self.shared:
                if self.limit is not None and self.new_evaluations == self.limit:
                    self.requests -= 1
                    raise EvaluationLimit
                self.shared[key] = evaluate_design(key, self.config)
                self.new_evaluations += 1
            evaluation = self.shared[key]
            self.cache[key] = evaluation
            if evaluation["geometry_valid"] and evaluation["numerically_feasible"]:
                self.archive.append(evaluation)
            if not evaluation["geometry_valid"]:
                self.failures.append({"parameters": evaluation["parameters"],
                                      "reason": evaluation["failure_reason"]})
            valid, feasible = evaluation["geometry_valid"], evaluation["numerically_feasible"]
            previous_best = self.trace[-1]["best_numerically_feasible_area"] if self.trace else None
            area = _footprint(evaluation) if valid else None
            best = min(previous_best, area) if feasible and previous_best is not None else (
                area if feasible else previous_best)
            self.trace.append({
                "evaluation_index": len(self.trace) + 1,
                "parameters": evaluation["parameters"], "geometry_valid": valid,
                "numerically_feasible": feasible, "failure_reason": evaluation["failure_reason"],
                "folded_footprint": area,
                "material_area": evaluation["measurements"]["material_area"] if valid else None,
                "max_normalized_violation": evaluation["max_normalized_violation"],
                "best_numerically_feasible_area": best,
            })
            if valid and "fixed_box" in evaluation["measurements"]:
                box = evaluation["measurements"]["fixed_box"]
                self.trace[-1].update(stowage_box_footprint=box["footprint"], stowage_box_height=box["height"])
        return self.cache[key]

    def counts(self):
        """Search budget counts; failed geometry attempts consume one entry too."""
        return {"distinct_design_evaluations": len(self.cache), "requests": self.requests,
                "cache_hits": self.requests - len(self.cache),
                "geometry_failures": len(self.failures),
                "valid_geometry": len(self.cache) - len(self.failures),
                "numerically_feasible": len(self.archive),
                "valid_but_infeasible": len(self.cache) - len(self.failures) - len(self.archive)}


def _footprint(evaluation):
    return evaluation["measurements"]["folded"]["projected_rectangle_area"]


def optimize_design(config, *, objective_metric="folded_footprint",
                    evaluation_budget=None, shared_evaluations=None):
    """Shared small SLSQP runner, including failures and feasible archive fallback.

    The selected design is the lowest-area valid, numerically feasible evaluation
    seen (including the seed and finite-difference probes), not necessarily the
    solver's returned point. Rebuild it without the cache and validate its path.
    """
    if objective_metric == "folded_footprint":
        measure_objective = _footprint
        objective_label = "folded enclosing rectangle"
    elif objective_metric == "material_area":
        def measure_objective(evaluation):
            return evaluation["measurements"]["material_area"]

        objective_label = "actual sheet area"
    elif objective_metric in ("stowage_box_footprint", "stowage_box_height"):
        dimension = objective_metric.removeprefix("stowage_box_")

        def measure_objective(evaluation):
            return evaluation["measurements"]["fixed_box"][dimension]

        objective_label = f"fixed stowage box {dimension}"
    else:
        raise ValueError(f"Unknown objective metric: {objective_metric}")
    started = time.perf_counter()
    if evaluation_budget is not None and evaluation_budget < 1:
        raise ValueError("The SLSQP evaluation budget must be positive")
    evaluate = EvaluationCache(config, shared_evaluations, evaluation_budget)
    initial = evaluate(config.initial)
    reference = measure_objective(initial) if initial["geometry_valid"] else None
    constraint_count = len(initial["normalized_constraints"]) if initial["geometry_valid"] else 0
    history = []

    def record(x, source):
        e = evaluate(x)
        valid = e["geometry_valid"]
        history.append({
            "iteration": len(history), "source": source, **parameters_dict(x, config.variable_names),
            "folded_footprint": _footprint(e) if valid else None,
            "normalized_objective": measure_objective(e) / reference if valid else FAILURE_OBJECTIVE,
            "max_normalized_constraint_violation": max(
                0.0, -min(e["normalized_constraints"].values())
            ) if valid else -FAILURE_CONSTRAINT,
            "max_normalized_violation": e["max_normalized_violation"] if valid else -FAILURE_CONSTRAINT,
            "geometry_valid": valid, "numerically_feasible": e["numerically_feasible"],
            "failure_reason": e["failure_reason"],
        })

    record(config.initial, "initial")

    def objective(x):
        e = evaluate(x)
        return measure_objective(e) / reference if e["geometry_valid"] else FAILURE_OBJECTIVE

    def inequalities(x):
        e = evaluate(x)
        return (np.array(list(e["normalized_constraints"].values()), dtype=np.float64)
                if e["geometry_valid"] else np.full(constraint_count, FAILURE_CONSTRAINT))

    result, budget_exhausted = None, False
    if initial["geometry_valid"]:
        try:
            result = minimize(
                objective, np.array(config.initial, dtype=np.float64), method="SLSQP",
                jac=None, bounds=config.bounds,
                constraints={"type": "ineq", "fun": inequalities},
                callback=lambda x: record(x, "callback"),
                options={"maxiter": config.maxiter, "ftol": config.ftol, "eps": config.eps},
            )
        except EvaluationLimit:
            budget_exhausted = True
    if result is not None:
        search_seconds = time.perf_counter() - started
        search_counts = evaluate.counts()
        verification_started = time.perf_counter()
        # A previously unseen solver return is a verification, not a free search
        # attempt/candidate. Ordinary SLSQP returns an already evaluated point.
        returned_key = tuple(np.asarray(result.x, dtype=np.float64))
        return_rebuilds = int(returned_key not in evaluate.cache)
        returned = (evaluate.cache[returned_key] if not return_rebuilds
                    else evaluate_design(result.x, config))
        solver = {"success": bool(result.success), "status": int(result.status),
                  "message": str(result.message), "iterations": int(result.nit),
                  "function_evaluations": int(result.nfev),
                  "gradient_evaluations": int(result.njev),
                  "normalized_objective": float(result.fun), "returned_point": returned}
    else:
        search_seconds = time.perf_counter() - started
        search_counts = evaluate.counts()
        verification_started = time.perf_counter()
        return_rebuilds = 0
        solver = {"success": False, "status": None, "iterations": None if budget_exhausted else 0,
                  "message": "Distinct geometry evaluation budget reached" if budget_exhausted else
                  f"Not run: initial geometry invalid: {initial['failure_reason']}",
                  "returned_point": None}
    if evaluation_budget is not None:
        search_counts.update(new_geometry_evaluations=evaluate.new_evaluations,
                             reused_geometry_evaluations=len(evaluate.cache) - evaluate.new_evaluations,
                             budget_exhausted=budget_exhausted)

    selected = None
    validation = None
    if evaluate.archive:
        best = min(evaluate.archive, key=measure_objective)
        x = parameters_vector(best["parameters"], config.variable_names)
        selected = evaluate_design(x, config)
        if selected["geometry_valid"]:
            try:
                validation = validate_demo(build_model(x, config))
            except GeometryError as error:
                validation = {"passed": False, "reason": str(error)}
        else:
            validation = {"passed": False, "reason": selected["failure_reason"]}

    accepted = bool(selected and selected["geometry_valid"] and selected["numerically_feasible"]
                    and validation["passed"])
    improvement = 1 - measure_objective(selected) / reference if accepted else None
    stalled = bool(evaluate.failures and len(evaluate.cache) - len(evaluate.failures) <= 1)
    returned_point = solver["returned_point"]
    returned_feasible = bool(returned_point and returned_point["geometry_valid"]
                             and returned_point["numerically_feasible"])
    if not initial["geometry_valid"]:
        assessment = solver["message"]
    elif selected is None:
        assessment = "No valid, numerically feasible candidate was found."
    elif not accepted:
        assessment = "The archived candidate failed independent final acceptance."
    elif not solver["success"]:
        assessment = "A feasible archived candidate is available; SLSQP did not converge."
    elif stalled:
        assessment = "No meaningful valid progress beyond the seed; check geometry failure records."
    elif not returned_feasible:
        assessment = "SLSQP reported success, but its returned point is invalid or infeasible; report the archive separately."
    elif selected["parameters"] == initial["parameters"]:
        assessment = "SLSQP reported success; the best feasible candidate is still the seed, so no improvement is demonstrated."
    else:
        assessment = "SLSQP reported convergence; the selected candidate passed independent acceptance."

    return {
        "configuration": {**config.to_dict(), "objective": f"{objective_label} / initial {objective_label}"},
        "upstream_commit": UPSTREAM_COMMIT,
        "runtime": {"python": platform.python_version(),
                    "dependencies": {n: importlib.metadata.version(n)
                                     for n in ("numpy", "scipy", "matplotlib")}},
        "initial_design": initial, "objective_reference_area": reference,
        "solver": solver, "selected_feasible_candidate": selected,
        "solver_returned_point_feasible": returned_feasible,
        "selected_source": ("initial seed" if selected and selected["parameters"] == initial["parameters"]
                            else "evaluated feasible archive" if selected else None),
        "selected_independently_accepted": accepted,
        "selected_path_validation": validation,
        "objective_improvement_fraction": improvement,
        "objective_improved": bool(improvement is not None and improvement > 0),
        "geometry_failures_prevented_progress": stalled,
        "active_normalized_margins": {
            k: v for k, v in {**selected["normalized_constraints"],
                             **selected["normalized_bound_margins"]}.items()
            if abs(v) <= config.feasibility_tolerance
        } if accepted else {},
        "assessment": assessment, "collision_status": "not screened",
        "selection_rule": f"minimum {objective_label} among all valid evaluations feasible within independent tolerance; includes finite-difference probes and seed",
        "evaluation_counts": {"requests": evaluate.requests, "unique_design_evaluations": len(evaluate.cache),
                              "cache_hits": evaluate.requests - len(evaluate.cache),
                              "geometry_failures": len(evaluate.failures),
                              "feasible_archive_size": len(evaluate.archive),
                              "independent_selected_evaluations": int(selected is not None),
                              "independent_selected_path_validations": int(validation is not None),
                              "independent_solver_return_evaluations": return_rebuilds},
        "search_evaluation_counts": search_counts,
        "evaluation_trace": evaluate.trace,
        "search_elapsed_seconds": search_seconds,
        "verification_elapsed_seconds": time.perf_counter() - verification_started,
        "geometry_failures": evaluate.failures,
        "feasible_archive": [{"parameters": e["parameters"], "folded_footprint": _footprint(e),
                              "max_normalized_violation": e["max_normalized_violation"]}
                             for e in evaluate.archive],
        "history": history, "elapsed_seconds": time.perf_counter() - started,
    }


def optimize_uniform(config=None):
    """Preserve the original three-variable entry point and defaults."""
    return optimize_design(config or UniformMiuraConfig())


def save_outputs(report, output_dir):
    """Write even unsuccessful solves; only export designs with valid geometry."""
    # Plot imports remain outside the numerical optimization path.
    from folding_demo.studies.miura.optimization_plots import save_comparison, save_convergence, save_crease_comparison
    from .output_paths import protect_inputs

    baseline = report.get("uniform_baseline")
    if baseline:
        protect_inputs(output_dir, ("report.json", "history.csv", "convergence.png", "comparison.png",
                                   "initial_coordinates.npz", "selected_coordinates.npz"),
                       (baseline["source_report"],))
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    with (output_dir / "history.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(report["history"][0]))
        writer.writeheader()
        writer.writerows(report["history"])
    save_convergence(report, output_dir / "convergence.png")
    designs = {}
    for name, evaluation in (("initial", report["initial_design"]),
                             ("selected", report["selected_feasible_candidate"])):
        if evaluation is None or not evaluation["geometry_valid"]:
            # A failed rerun must not leave an older candidate beside its report.
            (output_dir / f"{name}_coordinates.npz").unlink(missing_ok=True)
            continue
        p = evaluation["parameters"]
        model = model_from_parameters(p, panel_rows=report["configuration"]["panel_rows"],
                                      panel_columns=report["configuration"]["panel_columns"])
        designs[name] = {"flat": model.flat_vertices,
                         "deployed": model.fold(np.pi / 2), "folded": model.fold(np.pi),
                         "faces": model.faces, "frame_origin_world": model.origin,
                         "frame_basis_columns_world": model.basis}
        parameter_key = "parameters_a_b_alpha_delta" if "delta_radians" in p else "parameters_a_b_alpha"
        np.savez(output_dir / f"{name}_coordinates.npz", **designs[name],
                 **{parameter_key: np.array(parameters_vector(p))},
                 gamma_radians=np.array([0, np.pi / 2, np.pi]))
    if designs:
        if report["configuration"]["design_family"] == "nonuniform_miura":
            save_crease_comparison(designs, report, output_dir / "comparison.png")
        else:
            save_comparison(designs, report, output_dir / "comparison.png")
    else:
        (output_dir / "comparison.png").unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/uniform_miura"))
    defaults = UniformMiuraConfig()
    parser.add_argument("--maxiter", type=int, default=defaults.maxiter)
    parser.add_argument("--ftol", type=float, default=defaults.ftol)
    parser.add_argument("--eps", type=float, default=defaults.eps)
    args = parser.parse_args()
    report = optimize_uniform(UniformMiuraConfig(maxiter=args.maxiter, ftol=args.ftol, eps=args.eps))
    save_outputs(report, args.output_dir)
    print(f"Solver success: {report['solver']['success']} | {report['solver']['message']}")
    print(report["assessment"])
    for name, e in (("Initial", report["initial_design"]),
                    ("Selected", report["selected_feasible_candidate"])):
        if e is None or not e["geometry_valid"]:
            print(f"{name}: no valid geometry")
            continue
        p, m = e["parameters"], e["measurements"]
        print(f"{name}: a={p['a']:.9f}, b={p['b']:.9f}, alpha={p['alpha_degrees']:.9f} deg")
        print(f"  deployed={m['deployed']['projected_width']:.9f} x "
              f"{m['deployed']['projected_length']:.9f}, material={m['material_area']:.9f}, "
              f"folded footprint={m['folded']['projected_rectangle_area']:.9f}")
        print(f"  geometry valid={e['geometry_valid']}, numerically feasible={e['numerically_feasible']}, "
              f"max normalized violation={e['max_normalized_violation']:.3e}")
    print(f"Selected path validation: {report['selected_path_validation'] and report['selected_path_validation']['passed']}")
    print(f"Objective improvement fraction: {report['objective_improvement_fraction']}")
    print(f"Active constraints/bounds: {report['active_normalized_margins']}")
    print("Collision status: not screened")
    print(f"Saved outputs to {args.output_dir.resolve()}")
    if (not report["solver"]["success"] or not report["solver_returned_point_feasible"]
            or not report["selected_independently_accepted"]
            or report["geometry_failures_prevented_progress"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
