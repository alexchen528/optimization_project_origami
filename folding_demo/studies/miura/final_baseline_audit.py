"""Paired 4x4 footprint audit with a separate near-closure collision gate."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import time

import numpy as np
import scipy
from scipy.stats import qmc

from folding_demo.adapter import UPSTREAM_COMMIT
from .benchmark import collision_screen_passed, verify_candidate
from folding_demo.config import UniformMiuraConfig
from folding_demo.deployment import check_deployment_window
from .deployment_window_study import RELATIVE_GUARD, study_config, verify_window_candidate
from folding_demo.evaluate import build_model, evaluate_design, parameters_dict, parameters_vector
from folding_demo.geometry import GeometryError
from folding_demo.studies.layout_coverage.layout_sweep import CAP
from .material_budget_sweep import active_constraints
from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.optimize import optimize_design
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from folding_demo.screen_collisions import GAMMAS, RECHECK_OFFSET, screen_model

OUTPUT = Path("outputs/final_baseline_audit")
CASES = (("nominal_loose", 16., 0., 5.), ("nominal_tight", CAP, 0., 5.), ("window_tight", CAP, 5., 15.))
FAMILIES = ("uniform", "nonuniform")
SEED = 78421
SOBOL_COUNT = 64
ALTERNATIVE = (.5, 2., float(np.deg2rad(37.8324)))
REVIEW_DEGREES = 179.91773
NEAR_DEGREES = np.unique(np.r_[np.arange(179500, 180001) / 1000,
                               np.arange(179917720, 179917741) / 1e6])
NEAR_GAMMAS = np.deg2rad(NEAR_DEGREES)
COMMAND = ("conda run --no-capture-output -n origami python "
           "-m folding_demo.final_baseline_audit --workers 3")


def saved_inputs():
    sources = {}

    def read(study):
        path = f"outputs/{study}/report.json"
        raw = (REPOSITORY_ROOT / path).read_bytes()
        revision = subprocess.check_output(["git", "log", "-1", "--format=%H", "--", path], cwd=REPOSITORY_ROOT).decode().strip()
        if raw != subprocess.check_output(["git", "show", f"{revision}:{path}"], cwd=REPOSITORY_ROOT):
            raise ValueError(f"{path} differs from its saved revision")
        sources[path] = {"revision": revision, "sha256": hashlib.sha256(raw).hexdigest()}
        return json.loads(raw)

    def record(study, source, winner, family):
        x = parameters_vector(winner["parameters"])
        if family == "uniform":
            if any(x[3:]):
                raise ValueError("A uniform incumbent has a nonzero adjustment")
            x = x[:3]
        area = (winner["measurements"]["folded"]["projected_rectangle_area"] if "measurements" in winner
                else winner["folded_footprint"])
        return {"source": source, "path": f"outputs/{study}/report.json", "x": x, "prior_footprint_cm2": CM**2 * area}

    benchmark = read("benchmark")
    material = read("material_budget_sweep")
    layout = read("layout_sweep")
    previous_audit = read("layout_verification")
    deployment = read("deployment_window_study")

    def material_winner(cap, family):
        cell, = [c for c in material["results"] if c["material_cap"] == cap]
        return cell["families"][family]["winner"]

    def layout_winner(window, family):
        cell, = [c for c in layout["cases"] if c["family"] == family and c["panel_rows"] == c["panel_columns"] == 4
                 and c["minimum_width_cm"] == 40. and c["activation_half_width_degrees"] == window]
        return cell["winner"]

    def deployment_winner(family):
        setting = "uniform" if family == "uniform" else "nonuniform_delta_5"
        cell, = [c for c in deployment["cells"] if c["design_setting"]["id"] == setting
                 and c["activation_half_width_degrees"] == 0]
        return cell["winner"]

    references = {}
    for f in FAMILIES:
        b = (benchmark["setup"]["baseline_verification"]["evaluation"] if f == "uniform"
             else benchmark["slsqp"]["verification"]["selected_candidate"])
        w, = [c["winner"] for c in previous_audit["width_study"]
              if c["key"] == [[4, 4], 40., 5., f] and c["stage"] == "independent_width"]
        references["nominal_loose", f] = [
            record("benchmark", "prior_benchmark", b, f),
            record("material_budget_sweep", "saved_cap_16_sweep", material_winner(16., f), f),
        ]
        references["nominal_tight", f] = [
            record("material_budget_sweep", "prior_tight_material_sweep", material_winner(CAP, f), f),
            record("deployment_window_study", "saved_guarded_nominal", deployment_winner(f), f),
        ]
        if f == "uniform":
            references["nominal_tight", f].append(
                record("layout_sweep", "saved_alternate_uniform", layout_winner(0., f), f))
        references["window_tight", f] = [
            record("layout_sweep", "prior_layout_headline", layout_winner(5., f), f),
            record("layout_verification", "saved_layout_followup", w, f),
        ]
    return references, sources


def paired_starts():
    low, high = np.array(UniformMiuraConfig.bounds).T
    shape = qmc.Sobol(d=3, scramble=True, seed=SEED).random_base2(6)
    return [tuple(map(float, x)) for x in qmc.scale(shape, low, high)]


def family_config(cap, window, delta, family):
    setting = {"design_delta_bound_degrees": 0. if family == "uniform" else delta}
    point = {"uniform_parameters": parameters_dict(ALTERNATIVE)}
    return tuple(study_config(setting, window, cap, point, guarded=guarded) for guarded in (False, True))


def family_starts(family, prior):
    def lift(x):
        return x if family == "uniform" else (*x, 0.)

    return [{"source": "paired_sobol", "sobol_index": i, "x": lift(x)}
            for i, x in enumerate(paired_starts(), 1)] + [
                {"source": "alternative_uniform", "x": lift(ALTERNATIVE)},
                {"source": prior["source"], "x": prior["x"]},
            ]


def audit_check(x, original, window, *, featured=False):
    check = verify_window_candidate(x, original, window, original.deployment_gammas)
    geometry_valid = check["original_evaluation"]["geometry_valid"]
    if featured and geometry_valid:
        if check["dense_deployment"] is None:
            # Keep raw signed spans for historical points rejected for material or bounds.
            check["dense_deployment"] = check_deployment_window(x, original, window)
        if check["finalist_verification"] is None:
            # The historical collision replay remains useful after an original-margin rejection.
            check["finalist_verification"] = verify_candidate(x, original)
    near = None
    if check["passed"] or (featured and geometry_valid):
        try:
            near = screen_model(build_model(x, original), angles=NEAR_GAMMAS)
            review = next(r for r in near["states"] if r["gamma_radians"] == np.deg2rad(REVIEW_DEGREES))
            near = {k: v for k, v in near.items() if k != "states"} | {"external_review_state": review}
        except GeometryError as error:
            near = {"status": "inconclusive", "reason": str(error)}
    passed = bool(check["passed"] and near and "states_requested" in near
                  and collision_screen_passed(near, original.panel_rows*original.panel_columns,
                                              expected_states=len(NEAR_GAMMAS)))
    standard = (check["finalist_verification"] or {}).get("collision_screen")
    rejection = check["rejection_stage"] if not check["passed"] else (None if passed else "near_closure_collision_screen")
    return {"x": x, "passed": passed, "rejection_stage": rejection, "original_verification": check,
            "standard_collision_status": standard["status"] if standard else "not_screened",
            "near_closure": near, "near_closure_status": near["status"] if near else "not_screened"}


def rank_candidates(pool, verify):
    """Keep checking in footprint order when a higher rank fails either screen."""
    attempts = []
    for x, candidate in sorted(pool.items(), key=lambda p: p[1]["footprint"]):
        check = verify(x)
        attempts.append({**candidate, "rank": len(attempts) + 1, "check_id": check["check_id"],
                         "passed": check["passed"], "rejection_stage": check["rejection_stage"]})
        if check["passed"]:
            return attempts[-1], attempts
    return None, attempts


def run_family(case, family, refs, uniform_candidate=None):
    name, cap, window, delta = case
    original, guarded = family_config(cap, window, delta, family)
    pool, runs, checks = {}, [], {}
    visited, alternative_pool = set(), {}

    def verify(x, *, featured=False):
        if x not in checks:
            checks[x] = {"check_id": len(checks) + 1, **audit_check(x, original, window, featured=featured)}
        return checks[x]

    def include(x, area, source, **origin):
        pool.setdefault(x, {"x": x, "footprint": area, "source": source, **origin})

    transfers = []
    if uniform_candidate:
        transfers.append({"source": "audited_uniform_at_delta_zero", "path": None,
                          "x": (*uniform_candidate["x"], 0.), "prior_footprint_cm2": None})
    references = []
    for ref in [*refs, *transfers]:
        x = ref["x"]
        check = verify(x, featured=True)
        e = check["original_verification"]["original_evaluation"]
        if e["geometry_valid"]:
            include(x, e["measurements"]["folded"]["projected_rectangle_area"], ref["source"])
        references.append({**ref, "check_id": check["check_id"], "passed": check["passed"]})

    for start_id, start in enumerate(family_starts(family, refs[0]), 1):
        run = optimize_design(replace(guarded, initial=start["x"]))
        trace = run["evaluation_trace"]
        visited.update(parameters_vector(p["parameters"]) for p in trace if p["parameters"])
        archive = [p for p in trace if p["numerically_feasible"]]
        for point in archive:
            x = parameters_vector(point["parameters"])
            origin = {"start_id": start_id, "evaluation_index": point["evaluation_index"],
                      "sobol_index": start.get("sobol_index")}
            include(x, point["folded_footprint"], start["source"], **origin)
            if start["source"] == "alternative_uniform" and family == "uniform":
                alternative_pool[x] = {"x": x, "footprint": point["folded_footprint"], "source": start["source"], **origin}
        returned = run["solver"]["returned_point"]
        runs.append({
            "start_id": start_id, "start": start, "solver": {k: v for k, v in run["solver"].items() if k != "returned_point"},
            "counts": run["search_evaluation_counts"], "runner_finalization_counts": run["evaluation_counts"],
            "initial_guarded_feasible": run["initial_design"]["numerically_feasible"],
            "returned_parameters": returned["parameters"] if returned else None,
            "returned_guarded_feasible": run["solver_returned_point_feasible"],
            "returned_footprint": (returned["measurements"]["folded"]["projected_rectangle_area"]
                                   if returned and returned["geometry_valid"] else None),
            "best_guarded_footprint": min((p["folded_footprint"] for p in archive), default=None),
            "history": run["history"], "geometry_failures": run["geometry_failures"],
            "elapsed_seconds": run["elapsed_seconds"],
        })
    winner, ranked = rank_candidates(pool, verify)
    alternative, alternative_checks = rank_candidates(alternative_pool, verify)
    print(f"{name} {family}: {CM**2 * winner['footprint']:.8f} cm², {winner['source']}" if winner
          else f"{name} {family}: unresolved after {len(ranked)} checks", flush=True)
    if winner:
        winner = {**winner, "verification": checks[winner["x"]],
                  "active_guarded_constraints": active_constraints(
                      evaluate_design(winner["x"], guarded), guarded.feasibility_tolerance)[1]}
    return {"name": name, "family": family, "cap_cm2": CM**2 * cap, "window_half_width_deg": window,
            "delta_limit_deg": 0. if family == "uniform" else delta,
            "original_config": original.to_dict(), "guarded_config": guarded.to_dict(), "references": references,
            "runs": runs, "candidate_count": len(pool), "ranked_checks": ranked, "checks": list(checks.values()),
            "new_local_evaluations": sum(r["counts"]["distinct_design_evaluations"] for r in runs),
            "unique_local_parameter_keys": len(visited), "alternative_uniform_winner": alternative,
            "alternative_uniform_ranked_checks": alternative_checks,
            "winner": winner}


def run_case(job):
    case, refs = job
    uniform = run_family(case, "uniform", refs[case[0], "uniform"])
    adjustable = run_family(case, "nonuniform", refs[case[0], "nonuniform"], uniform["winner"])
    return uniform, adjustable


def run(output, workers):
    from .final_baseline_audit_outputs import save

    started = time.perf_counter()
    refs, sources = saved_inputs()
    protect_inputs(output, ("verification.json", "summary.csv", "per_start.csv", "reproduce.txt"),
                   tuple(REPOSITORY_ROOT / path for path in sources))
    jobs = [(case, refs) for case in CASES]
    if workers == 1:
        cases = list(map(run_case, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            cases = list(executor.map(run_case, jobs))
    report = {
        "source_reports": sources, "sobol_seed": SEED, "sobol_starts_per_family": SOBOL_COUNT,
        "alternative_start": ALTERNATIVE, "relative_guard": RELATIVE_GUARD,
        "standard_collision_gammas_radians": GAMMAS.tolist(), "near_closure_gammas_degrees": NEAR_DEGREES.tolist(),
        "external_review_gamma_degrees": REVIEW_DEGREES, "collision_recheck_offset_radians": RECHECK_OFFSET,
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                    "upstream_commit": UPSTREAM_COMMIT, "workers": workers},
        "results": [result for pair in cases for result in pair], "elapsed_seconds": time.perf_counter() - started,
    }
    save(report, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    run(args.output_dir, args.workers)


if __name__ == "__main__":
    main()
