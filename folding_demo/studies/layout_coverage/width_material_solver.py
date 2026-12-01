"""Matched exact-evaluation budgets for the two shape exploration methods."""

from dataclasses import replace
import time

import numpy as np
from scipy.optimize import differential_evolution

from folding_demo.layout_search import measure_reference, shape_bounds, shape_parameters, size_shape, sobol_shapes
from .layout_sweep import CAP
from folding_demo.optimize import EvaluationLimit
from .width_material_study import HALF_WIDTH, region, search_pool, study_search, summarize_search
from folding_demo.evaluate import parameters_vector

SOLVER_CASES = ((44.1875, CAP * 100), (44.25, CAP * 100), (44.25, 1052.))
SOLVER_SEEDS = (81201, 81202, 81203)
METHODS = ("sobol", "differential_evolution")
EXPLORATION_BUDGET = 2048
LOCAL_BUDGET = 400


def explore(search, method, seed, budget=EXPLORATION_BUDGET):
    started = time.perf_counter()
    config = replace(search.guarded, enforce_panel_limits=False)
    scores, sized, failures, restarts = {}, [], [], 0
    requests = 0

    def score(x):
        nonlocal requests
        if x not in scores:
            if len(scores) == budget:
                raise EvaluationLimit
            shape, failure = measure_reference(x, config, len(scores) + 1)
            if failure:
                failures.append(failure)
                value = 1e6
            else:
                s = {**size_shape(shape, search.guarded, HALF_WIDTH), "source": method}
                sized.append(s)
                area = s["scaled_area"]
                value = area / (1 + area) if s["numerically_feasible"] else 1 + s["max_normalized_violation"]
            scores[x] = value
        requests += 1
        return scores[x]

    if method == "sobol":
        for x in sobol_shapes(config, budget, seed):
            score(x)
        if len(scores) != budget:
            raise RuntimeError("Sobol prefix did not supply the specified distinct budget")
    elif method == "differential_evolution":
        rng = np.random.default_rng(seed)
        while len(scores) < budget:
            count = len(scores)
            try:
                differential_evolution(lambda q: score(shape_parameters(q)), shape_bounds(config), rng=rng,
                                       polish=False, maxiter=budget, popsize=15, tol=0., atol=0.)
            except EvaluationLimit:
                break
            if len(scores) == count:
                raise RuntimeError("DE restart produced no new shape geometry")
            restarts += int(len(scores) < budget)
    else:
        raise ValueError(f"Unknown exploration method: {method}")
    return sized, {"distinct_geometry_evaluations": len(scores), "requests": requests,
                   "cache_hits": requests - len(scores), "geometry_failures": len(failures),
                   "failed_geometries": failures, "restarts": restarts,
                   "guarded_feasible_count": sum(s["numerically_feasible"] for s in sized),
                   "elapsed_seconds": time.perf_counter() - started}


def run_trial(width, cap, method, seed):
    started = time.perf_counter()
    search = study_search(width, cap, "nonuniform")
    sized, exploration = explore(search, method, seed)
    local_started = time.perf_counter()
    pool, _, shared = search_pool(search, sized, local_budget=LOCAL_BUDGET)
    local = {"distinct_geometry_evaluations": len(shared),
             "geometry_failures": sum(not e["geometry_valid"] for e in shared.values()),
             "requests": sum(run["counts"]["requests"] for run in search.solves.values()),
             "elapsed_seconds": time.perf_counter() - local_started}
    local["cache_hits"] = local["requests"] - local["distinct_geometry_evaluations"]
    verify_started = time.perf_counter()
    winner, attempts = search.rank_pool(pool)
    compact = winner if winner and region(parameters_vector(winner["parameters"])) == "compact" else None
    compact_attempts = []
    if winner and compact is None:
        compact, compact_attempts = search.rank_pool([p for p in pool if region(p[1]) == "compact"])
    return {"width_cm": width, "cap_cm2": cap, "method": method, "seed": seed, "exploration": exploration,
            "local": local, "winner": winner, "compact": compact,
            "numerical_pool_unique": len({p[1] for p in pool}),
            "best_guarded_footprint": min((p[0] for p in pool), default=None),
            "attempts": attempts, "compact_attempts": compact_attempts,
            "verification_seconds": time.perf_counter() - verify_started,
            "elapsed_seconds": time.perf_counter() - started, **summarize_search(search)}
