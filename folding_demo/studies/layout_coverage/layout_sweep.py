"""Screened panel-layout and deployed-width sweep for the single-adjustment Miura family."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import importlib.metadata
import os
from pathlib import Path
import platform
import time

import numpy as np

from folding_demo.adapter import UPSTREAM_COMMIT
from folding_demo.config import NonuniformMiuraConfig, TwoAdjustmentMiuraConfig, UniformMiuraConfig
from folding_demo.deployment import activation_grid
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD, verify_window_candidate
from folding_demo.evaluate import evaluate_design, parameters_dict, parameters_vector
from folding_demo.layout_search import promising_starts, reference_shapes, size_shape
from folding_demo.studies.miura.material_budget_sweep import active_constraints
from folding_demo.optimize import optimize_design
from folding_demo.screen_collisions import GAMMAS, RELATIVE_TOLERANCE, ROUNDOFF_RELATIVE, SENSITIVITY_FACTOR, RECHECK_OFFSET

LAYOUTS = ((4, 4), (4, 6), (6, 4), (6, 6))
WIDTHS_CM = (40.0, 42.5, 45.0, 50.0)
HALF_WIDTHS = (0.0, 5.0)
FAMILIES = ("uniform", "nonuniform")
CAP = 10.48379401448461
LENGTH = 3.0
BUDGETS = (512, 1024, 2048)
MAX_STARTS = 8
CHANGE_THRESHOLD = 0.005


def case_config(layout, width_cm, half_width, family, guarded=False):
    if family == "uniform":
        config = UniformMiuraConfig(enforce_panel_limits=True)
    elif family == "two_adjustments":
        config = TwoAdjustmentMiuraConfig()
    else:
        limit = float(np.deg2rad(15))
        config = NonuniformMiuraConfig(bounds=UniformMiuraConfig.bounds + ((-limit, limit),))
    guard = RELATIVE_GUARD if guarded else 0.0
    return replace(config, panel_rows=layout[0], panel_columns=layout[1],
                   min_width=width_cm / config.centimeters_per_unit * (1 + guard),
                   min_length=LENGTH * (1 + guard), max_material_area=CAP * (1 - guard),
                   deployment_gammas=activation_grid(half_width, 5))


def sample_layout(layout, family, seed):
    started = time.perf_counter()
    config = case_config(layout, WIDTHS_CM[0], HALF_WIDTHS[-1], family)
    # The first two budgets use prefixes. Keep the tail available to the cases
    # that need 2048 without rebuilding the first 1024 or the shared geometry.
    shapes, failures = reference_shapes(replace(config, enforce_panel_limits=False), BUDGETS[-1], seed)
    return shapes, {"panel_rows": layout[0], "panel_columns": layout[1], "family": family, "seed": seed,
                    "failures": failures, "valid_reference_shapes": len(shapes),
                    "reference_points_measured": BUDGETS[-1], "elapsed_seconds": time.perf_counter() - started}


class CaseSearch:
    """All caches are exact and local to one layout, width, window and family."""

    def __init__(self, layout, width_cm, half_width, family, shapes, *,
                 objective_metric="folded_footprint", material_ceiling=None):
        self.half_width = half_width
        self.config = case_config(layout, width_cm, half_width, family)
        self.guarded = case_config(layout, width_cm, half_width, family, guarded=True)
        if material_ceiling is not None:
            self.config = replace(self.config, max_material_area=material_ceiling)
            self.guarded = replace(self.guarded, max_material_area=material_ceiling)
        self.objective_metric = objective_metric
        self.shapes = shapes
        self.solves = {}
        self.checks = {}
        self.budgets = []

    def verify(self, x):
        if x not in self.checks:
            check = verify_window_candidate(x, self.config, self.half_width, self.config.deployment_gammas)
            self.checks[x] = {"check_id": len(self.checks) + 1, "parameters": parameters_dict(x), **check}
        return self.checks[x]

    def solve(self, start, budget, **options):
        x = start["x"]
        if x not in self.solves:
            optimized = optimize_design(replace(self.guarded, initial=x), objective_metric=self.objective_metric,
                                        **options)
            returned = optimized["solver"]["returned_point"]
            self.solves[x] = {"start_id": len(self.solves) + 1, "start": start, "first_budget": budget,
                              "solver": {k: v for k, v in optimized["solver"].items() if k != "returned_point"},
                              "initial_numerically_feasible": optimized["initial_design"]["numerically_feasible"],
                              "returned_parameters": returned["parameters"] if returned else None,
                              "returned_numerically_feasible": optimized["solver_returned_point_feasible"],
                              "returned_max_normalized_violation": returned["max_normalized_violation"] if returned else None,
                              "counts": optimized["search_evaluation_counts"], "history": optimized["history"],
                              "elapsed_seconds": optimized["elapsed_seconds"],
                              "feasible_trace": [r for r in optimized["evaluation_trace"] if r["numerically_feasible"]],
                              "geometry_failures": optimized["geometry_failures"]}
        return self.solves[x]

    def rank_pool(self, pool):
        seen, attempts = set(), []
        for area, x, source in sorted(pool, key=lambda entry: entry[0]):
            if x in seen:
                continue
            seen.add(x)
            check = self.verify(x)
            attempts.append({"check_id": check["check_id"], "search_area": area, **source})
            if check["passed"]:
                return self.winner(check, source, len(attempts)), attempts
        return None, attempts

    def winner(self, check, source, rank):
        original = check["original_evaluation"]
        measured = evaluate_design(parameters_vector(original["parameters"]), self.guarded)
        active, labels = active_constraints(measured, self.guarded.feasibility_tolerance)
        m = original["measurements"]
        dense = check["dense_deployment"]
        return {"check_id": check["check_id"], "parameters": original["parameters"],
                "folded_footprint": m["folded"]["projected_rectangle_area"],
                "material_area": m["material_area"], "rank": rank, "source": source,
                "worst_width": dense["worst_width"], "worst_length": dense["worst_length"],
                "original_cap_margin": self.config.max_material_area - m["material_area"],
                "guarded_cap_margin": self.guarded.max_material_area - m["material_area"],
                "active_guarded_constraints": labels, "active_guarded_normalized_margins": active,
                "guarded_max_normalized_violation": measured["max_normalized_violation"],
                "collision_status": check["finalist_verification"]["collision_screen"]["status"]}

    def run_budget(self, budget, uniform_winner=None):
        started = time.perf_counter()
        sized = [size_shape(shape, self.guarded, self.half_width) for shape in self.shapes if shape.sample <= budget]
        starts = promising_starts(sized, MAX_STARTS, self.guarded.bounds)
        pool = [(s["scaled_area"], s["x"], {"source": "sobol", "sample": s["sample"]})
                for s in sized if s["numerically_feasible"]]
        runs = [self.solve(start, budget) for start in starts]
        for run in runs:
            pool.extend((r["folded_footprint"], parameters_vector(r["parameters"]),
                         {"source": "slsqp", "start_id": run["start_id"], "evaluation_index": r["evaluation_index"]})
                        for r in run["feasible_trace"])
        paired = None
        if uniform_winner is not None:
            x = (*parameters_vector(uniform_winner["parameters"]), 0.0)
            pool.append((uniform_winner["folded_footprint"], x, {"source": "verified_uniform", "budget": budget}))
        winner, attempts = self.rank_pool(pool)
        for attempt in attempts:
            attempt["search_footprint"] = attempt.pop("search_area")
        if uniform_winner is not None:
            # Verify the paired uniform winner even when a smaller nonuniform
            # design wins the rank-ordered verification first.
            check = self.verify((*parameters_vector(uniform_winner["parameters"]), 0.0))
            paired = {"check_id": check["check_id"], "passed": check["passed"]}
        result = {"sobol_budget": budget, "valid_reference_shapes": len(sized),
                  "numerically_feasible_sobol_shapes": sum(s["numerically_feasible"] for s in sized),
                  "start_ids": [run["start_id"] for run in runs], "candidate_pool_size": len(pool),
                  "candidate_pool_unique_size": len({x for _, x, _ in pool}),
                  "ranked_attempts": attempts, "uniform_candidate": paired, "winner": winner,
                  "elapsed_seconds": time.perf_counter() - started}
        self.budgets.append(result)
        return winner

    def result(self, change, triggers):
        verified = [(b["winner"]["folded_footprint"], b["sobol_budget"], b["winner"])
                    for b in self.budgets if b["winner"] is not None]
        _, budget, winner = min(verified, default=(None, None, None))
        return {"panel_rows": self.config.panel_rows, "panel_columns": self.config.panel_columns,
                "minimum_width_cm": self.config.min_width * self.config.centimeters_per_unit,
                "activation_half_width_degrees": self.half_width,
                "family": "nonuniform" if len(self.config.initial) == 4 else "uniform",
                "status": "verified design found" if winner else "no verified design found",
                "winner": winner, "winner_budget": budget, "budgets": self.budgets,
                "relative_footprint_change_512_to_1024": change, "2048_triggers": triggers,
                "solves": [{k: v for k, v in run.items() if k != "feasible_trace"} | {
                    "best_numerical_footprint": min((r["folded_footprint"] for r in run["feasible_trace"]), default=None)}
                    for run in self.solves.values()], "verification_checks": list(self.checks.values())}


def budget_change(first, second):
    if first is None or second is None:
        return None
    return second["folded_footprint"] / first["folded_footprint"] - 1


def run_pair(layout, width_cm, half_width, uniform_shapes, nonuniform_shapes):
    uniform, nonuniform = [CaseSearch(layout, width_cm, half_width, family, shapes)
                           for family, shapes in zip(FAMILIES, (uniform_shapes, nonuniform_shapes))]
    winners = []
    for budget in BUDGETS[:2]:
        u = uniform.run_budget(budget)
        winners.append((u, nonuniform.run_budget(budget, u)))
    changes = [budget_change(a, b) for a, b in zip(*winners)]
    triggers = {}
    for family, first, second, change in zip(FAMILIES, *winners, changes):
        if second is None:
            triggers[family] = "no verified result at 1024"
        elif first is None:
            triggers[family] = "first verified result at 1024"
        elif abs(change) > CHANGE_THRESHOLD:
            triggers[family] = "absolute change exceeded 0.5%"
    if triggers:
        # Extend both sides of a triggered comparison for equal search budgets.
        u = uniform.run_budget(BUDGETS[-1])
        nonuniform.run_budget(BUDGETS[-1], u)
    u, n = [search.result(change, triggers) for search, change in zip((uniform, nonuniform), changes)]
    savings = None
    if u["winner"] and n["winner"]:
        savings = 100 * (1 - n["winner"]["folded_footprint"] / u["winner"]["folded_footprint"])
    for cell in (u, n):
        cell["nonuniform_savings_percent"] = savings
    return u, n


def run_study(workers):
    started = time.perf_counter()
    shape_sets, sampling, cases = {}, [], []
    seeds = [20261127 + i for i in range(len(LAYOUTS))]
    with ProcessPoolExecutor(max_workers=workers) as executor:
        samples = {executor.submit(sample_layout, layout, family, seed): (layout, family)
                   for layout, seed in zip(LAYOUTS, seeds) for family in FAMILIES}
        for task in as_completed(samples):
            key = samples[task]
            shape_sets[key], info = task.result()
            sampling.append(info)
            print(f"{key}: {info['valid_reference_shapes']} valid reference shapes", flush=True)
        pairs = {executor.submit(run_pair, layout, width, h, *(shape_sets[layout, f] for f in FAMILIES)):
                 (layout, width, h) for layout in LAYOUTS for width in WIDTHS_CM for h in HALF_WIDTHS}
        for task in as_completed(pairs):
            pair = task.result()
            cases.extend(pair)
            results = [f"{c['winner']['folded_footprint'] * 100:.5f} cm²" if c["winner"] else c["status"] for c in pair]
            print(f"{pairs[task]}: uniform {results[0]}, nonuniform {results[1]}", flush=True)
    cases.sort(key=lambda c: (c["panel_rows"], c["panel_columns"], c["minimum_width_cm"],
                              c["activation_half_width_degrees"], FAMILIES.index(c["family"])))
    return {"study": __doc__, "upstream_commit": UPSTREAM_COMMIT, "python": platform.python_version(),
            "dependencies": {p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib")},
            "workers": workers, "layouts": LAYOUTS, "minimum_widths_cm": WIDTHS_CM,
            "minimum_length_cm": LENGTH * 10, "material_cap_cm2": CAP * 100,
            "activation_half_widths_degrees": HALF_WIDTHS, "relative_guard": RELATIVE_GUARD,
            "sobol_budgets": BUDGETS, "max_slsqp_starts_per_budget": MAX_STARTS,
            "relative_change_trigger": CHANGE_THRESHOLD,
            "base_configurations": {f: case_config(LAYOUTS[0], WIDTHS_CM[0], 0, f).to_dict() for f in FAMILIES},
            "activation_grids": [{"half_width_degrees": h, "optimization_radians": activation_grid(h, 5),
                                  "verification_radians": activation_grid(h, 401)} for h in HALF_WIDTHS],
            "collision_screen": {"activation_radians": GAMMAS.tolist(), "nearby_offset_radians": RECHECK_OFFSET,
                                 "relative_tolerance": RELATIVE_TOLERANCE, "roundoff_relative": ROUNDOFF_RELATIVE,
                                 "sensitivity_factor": SENSITIVITY_FACTOR},
            "analytic_minimum_panel_area_cm2": 12.5, "analytic_minimum_10x10_area_cm2": 1250.0,
            "sampling": sorted(sampling, key=lambda s: (s["panel_rows"], s["panel_columns"], FAMILIES.index(s["family"]))),
            "cases": cases, "elapsed_seconds_excluding_export": time.perf_counter() - started}


def main():
    from .layout_sweep_outputs import save_outputs

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/layout_sweep"))
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    args = parser.parse_args()
    report = run_study(args.workers)
    save_outputs(report, args.output_dir)
    print(f"Saved {len(report['cases'])} cases to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
