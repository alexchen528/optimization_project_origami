"""SLSQP epigraph solve with geometry cached across values of the auxiliary t."""

import time

import numpy as np
from scipy.optimize import minimize

from .evaluate import parameters_dict
from .optimize import EvaluationCache, EvaluationLimit, FAILURE_CONSTRAINT


def sample_coverages(evaluation):
    return [s["coverage"] for s in evaluation["measurements"]["deployment_samples"]]


def solve_coverage(config, x, shared, limit):
    started = time.perf_counter()
    cache = EvaluationCache(config, shared, limit)
    initial = cache(x)
    history = []
    exhausted = False
    result = None
    if initial["geometry_valid"]:
        initial_t = min(sample_coverages(initial))
        count = len(initial["normalized_constraints"]) + len(config.deployment_gammas)

        def constraints(point):
            evaluation = cache(point[:-1])
            if not evaluation["geometry_valid"]:
                return np.full(count, FAILURE_CONSTRAINT)
            return np.r_[list(evaluation["normalized_constraints"].values()),
                         np.asarray(sample_coverages(evaluation)) - point[-1]]

        def record(point, source):
            evaluation = cache(point[:-1])
            coverage = sample_coverages(evaluation) if evaluation["geometry_valid"] else None
            history.append({"source": source, "iteration": len(history),
                            "parameters": parameters_dict(point[:-1], config.variable_names),
                            "t": float(point[-1]), "solve_grid_minimum": min(coverage) if coverage else None,
                            "max_normalized_geometry_constraint_violation": evaluation["max_normalized_violation"],
                            "geometry_valid": evaluation["geometry_valid"], "failure_reason": evaluation["failure_reason"],
                            "numerically_feasible": bool(coverage and evaluation["numerically_feasible"]
                                                         and min(coverage) - point[-1] >= -config.feasibility_tolerance)})

        point = np.r_[x, initial_t]
        record(point, "initial")
        try:
            result = minimize(lambda p: -p[-1], point, method="SLSQP", bounds=(*config.bounds, (0., 1.)),
                              constraints={"type": "ineq", "fun": constraints},
                              callback=lambda p: record(p, "callback"),
                              options={"maxiter": config.maxiter, "ftol": config.ftol, "eps": config.eps})
        except EvaluationLimit:
            exhausted = True
    status = {"success": bool(result is not None and result.success),
              "status": int(result.status) if result is not None else None,
              "message": str(result.message) if result is not None else
              "Geometry budget reached" if exhausted else initial["failure_reason"],
              "returned_parameters": parameters_dict(result.x[:-1], config.variable_names) if result is not None else None,
              "returned_t": float(result.x[-1]) if result is not None else None}
    return ({"initial_parameters": parameters_dict(x, config.variable_names), "solver": status, "history": history,
             "geometry_evaluations_new": cache.new_evaluations, "evaluation_limit": limit,
             "geometry_failures": cache.failures, "counts": cache.counts(),
             "budget_reached": exhausted, "elapsed_seconds": time.perf_counter() - started}, cache.cache)
