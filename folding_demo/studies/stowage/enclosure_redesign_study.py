"""Minimize the folded footprint of the two 4x6 families with a stowage height cap."""

import argparse
from dataclasses import replace
from pathlib import Path
import time

import numpy as np

from folding_demo.adapter import MiuraDemo, UPSTREAM_COMMIT
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD, verify_window_candidate
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.geometry import GeometryError, check_geometry
from folding_demo.studies.layout_coverage.layout_coverage_study import LOCAL_LIMIT, SOBOL_COUNT, START_LIMIT, case_search
from folding_demo.layout_search import promising_starts, reference_shapes, size_shape
from folding_demo.studies.miura.material_budget_sweep import active_constraints
from folding_demo.near_closure_creases import interior_creases, measure_rotations
from .near_closure_study import (
    CAP_CM2, CM, HEIGHT_LIMIT, LAYOUT, SOURCE_COMMIT, TASK,
    load_saved_designs, measure_package, tied_creases,
)

OUTPUT = Path("outputs/enclosure_redesign_study")
SOLVE_ANGLES = (177., 178., 179., 180.)
DENSE_ANGLES = np.arange(17700, 18001) / 100
SEEDS = {"uniform": 63043, "nonuniform": 63044}
ANGLE_MATCH_TOL = 32 * np.finfo(float).eps


def enclosure_search(family, stowage_angles=SOLVE_ANGLES, deployment_angles=None):
    search = case_search(LAYOUT, family, CAP_CM2, TASK, deployment_angles)
    angles = tuple(map(float, np.deg2rad(stowage_angles)))
    search.config = replace(search.config, stowage_gammas=angles, max_stowage_height=HEIGHT_LIMIT / CM)
    search.guarded = replace(search.guarded, stowage_gammas=angles,
                             max_stowage_height=HEIGHT_LIMIT / CM * (1 - RELATIVE_GUARD))
    return search


def stowage_check(x):
    """Rebuild the geometry and check direct vertex extents on the dense grid."""
    model = MiuraDemo(*x, panel_rows=LAYOUT[0], panel_columns=LAYOUT[1])
    rows = []
    worst_vertices = None
    for degrees in DENSE_ANGLES:
        v = model.fold(np.deg2rad(degrees))
        check_geometry(model.flat_vertices, v, model.faces)
        dimensions, _ = measure_package(v)
        if worst_vertices is None or dimensions["height_cm"] > worst["height_cm"]:
            worst_vertices = v
            worst = {"gamma_degrees": degrees, **dimensions}
        rows.append({"gamma_degrees": degrees, **dimensions})
    creases = interior_creases(model.faces)
    _, remaining = measure_rotations(worst_vertices, model.faces, creases)
    return {
        "passed": bool(worst["height_cm"] <= HEIGHT_LIMIT), "state_count": len(rows),
        "worst_height_state": worst, "signed_height_margin_cm": HEIGHT_LIMIT - worst["height_cm"],
        "maximum_width_cm": max(r["width_cm"] for r in rows),
        "maximum_length_cm": max(r["length_cm"] for r in rows),
        "max_remaining_crease_degrees": np.rad2deg(max(remaining)),
        "least_closed_crease_ids": tied_creases(remaining, creases), "states": rows,
    }


def verify(x, search, *, control=False):
    check = {"x": x, "passed": False, "stowage": None, "layout_verification": None, "failure": None}
    try:
        stowage = stowage_check(x)
    except GeometryError as error:
        check["failure"] = str(error)
        return check
    check["stowage"] = stowage
    if stowage["passed"] or control:
        config = search.config
        if control:
            # Audit the old design against its old constraints even if it fails height.
            config = replace(config, stowage_gammas=None, max_stowage_height=None)
        base = verify_window_candidate(x, config, search.half_width, config.deployment_gammas)
        check["layout_verification"] = base
        if not base["passed"]:
            check["failure"] = base["reason"]
            return check
    check["passed"] = stowage["passed"]
    if not check["passed"]:
        check["failure"] = "Negative original height margin on dense stowage grid"
    return check


def sample_shapes(search, seed):
    config = search.guarded
    reference = replace(config, coverage_target=None, min_coverage=None, enforce_panel_limits=False,
                        stowage_gammas=None, max_stowage_height=None)
    shapes, failures = reference_shapes(reference, SOBOL_COUNT, seed)
    samples = [(shape.sample, size_shape(shape, config, search.half_width)["x"]) for shape in shapes]
    return samples, {"seed": seed, "sobol_draws": SOBOL_COUNT, "sized_draws": len(samples),
                     "reference_geometry_failures": failures}


def rank_samples(samples, config):
    ranked, failures = [], []
    for sample, x in samples:
        e = evaluate_design(x, config)
        if not e["geometry_valid"]:
            failures.append({"sample": sample, "x": x, "reason": e["failure_reason"]})
            continue
        ranked.append({"sample": sample, "x": x, "scaled_area": footprint(e),
                       "numerically_feasible": e["numerically_feasible"],
                       "max_normalized_violation": e["max_normalized_violation"]})
    return ranked, failures


def footprint(e):
    return e["measurements"]["folded"]["projected_rectangle_area"]


def refinement_trigger(check, search):
    stowage = check["stowage"]
    if stowage and not stowage["passed"]:
        g = stowage["worst_height_state"]["gamma_degrees"]
        if all(abs(np.deg2rad(g) - a) > ANGLE_MATCH_TOL for a in search.config.stowage_gammas):
            return {"window": "stowage", "gamma_degrees": g, "x": check["x"]}
    base = check["layout_verification"]
    if base and base["missed_deployment_violation"]:
        return {"window": "deployment", "gamma_degrees": base["dense_deployment"]["worst_violation"]["activation_gamma_degrees"],
                "gamma_radians": base["dense_deployment"]["worst_violation"]["activation_gamma_radians"],
                "x": check["x"]}
    return None


def verified_record(check, source, search):
    """Build a comparison row for a verified finalist or rebuilt control."""
    base = check["layout_verification"]
    evaluation = base["original_evaluation"]
    dense = base["dense_deployment"]
    stow = check["stowage"]
    guarded = evaluate_design(check["x"], search.guarded)
    _, active = active_constraints(guarded, search.guarded.feasibility_tolerance)
    worst = stow["worst_height_state"]
    params = evaluation["parameters"]
    original = search.config
    return {
        "status": "verified" if check["passed"] else "height_fail",
        "source": source, "a_cm": CM * params["a"], "b_cm": CM * params["b"],
        "alpha_deg": params["alpha_degrees"], "delta_deg": params.get("delta_degrees", 0.0),
        "footprint_cm2": CM**2 * footprint(evaluation),
        "material_cm2": CM**2 * evaluation["measurements"]["material_area"],
        "material_margin_cm2": CM**2 * evaluation["constraint_margins"]["material_area"],
        "worst_height_cm": worst["height_cm"], "worst_height_gamma_deg": worst["gamma_degrees"],
        "height_margin_cm": stow["signed_height_margin_cm"],
        "guarded_height_margin_cm": CM * search.guarded.max_stowage_height - worst["height_cm"],
        "stowage_width_max_cm": stow["maximum_width_cm"], "stowage_length_max_cm": stow["maximum_length_cm"],
        "worst_deployed_width_cm": dense["worst_width"]["centimeters"],
        "worst_deployed_length_cm": dense["worst_length"]["centimeters"],
        "width_margin_cm": CM * dense["worst_width"]["signed_margin"],
        "length_margin_cm": CM * dense["worst_length"]["signed_margin"],
        "worst_coverage_percent": 100 * dense["worst_coverage"]["value"],
        "worst_coverage_gamma_deg": dense["worst_coverage"]["activation_gamma_degrees"],
        "coverage_margin_pp": 100 * (dense["worst_coverage"]["value"] - original.min_coverage),
        "max_remaining_crease_deg_at_worst_height": stow["max_remaining_crease_degrees"],
        "least_closed_crease_ids": " ".join(stow["least_closed_crease_ids"]),
        "active_guarded_constraints": " | ".join(active),
        "collision_status": base["finalist_verification"]["collision_screen"]["status"],
    }


def run_round(search, samples, starts, checked):
    ranked, failures = rank_samples(samples, search.guarded)
    for s in promising_starts(ranked, START_LIMIT, search.guarded.bounds):
        if len(starts) == START_LIMIT:
            break
        starts.setdefault(s["x"], f"sobol_{s['sample']}")

    # Put independently checked witnesses first at exact duplicates, so their
    # provenance survives when an SLSQP archive contains the same parameters.
    pool = [(footprint(c["layout_verification"]["original_evaluation"]), x, source)
            for x, (c, source) in checked.items() if c["passed"]]
    pool.extend((s["scaled_area"], s["x"], f"sobol_{s['sample']}") for s in ranked if s["numerically_feasible"])
    shared, runs = {}, []
    for i, (x, source) in enumerate(starts.items(), 1):
        limit = (LOCAL_LIMIT - len(shared)) // (len(starts) + 1 - i)
        run = search.solve({"source": source, "x": x}, None, evaluation_budget=limit, shared_evaluations=shared)
        trace = run["feasible_trace"]
        pool.extend((r["folded_footprint"], parameters_vector(r["parameters"]), f"slsqp_archive_start_{i}")
                    for r in trace)
        p = run["returned_parameters"]
        returned = shared.get(parameters_vector(p)) if p else None
        runs.append({k: v for k, v in run.items() if k != "feasible_trace"} | {
            "evaluation_limit": limit,
            "returned_footprint_cm2": CM**2 * footprint(returned) if returned and returned["geometry_valid"] else None,
            "best_guarded_footprint_cm2": CM**2 * min(r["folded_footprint"] for r in trace) if trace else None,
        })

    seen, attempts, winner, trigger = set(), [], None, None
    for area, x, source in sorted(pool, key=lambda p: p[0]):
        if x in seen:
            continue
        seen.add(x)
        check = checked[x][0] if x in checked else verify(x, search)
        attempts.append({"source": source, "search_footprint_cm2": CM**2 * area, **check})
        if check["passed"]:
            winner = attempts[-1]
            break
        if trigger is None:
            trigger = refinement_trigger(check, search)
    return {
        "winner": winner, "runs": runs, "ranked_attempts": attempts, "refinement_trigger": trigger,
        "unique_pool_candidates": len({x for _, x, _ in pool}), "sized_geometry_failures": failures,
        "local_geometry_evaluations": len(shared),
        "local_geometry_failures": sum(not e["geometry_valid"] for e in shared.values()),
        "original_config": search.config.to_dict(), "guarded_config": search.guarded.to_dict(),
    }


def run_study():
    started = time.perf_counter()
    saved, _, hashes = load_saved_designs()
    controls, samples, counts, cases = {}, {}, {}, {f: [] for f in SEEDS}
    best = {}
    for row, winner in saved:
        family = row["family"]
        search = enclosure_search(family)
        x = parameters_vector(winner["parameters"])
        check = verify(x, search, control=True)
        if not (check["layout_verification"] or {}).get("passed"):
            raise ValueError(f"The saved {family} design did not reproduce its original verification")
        controls[family] = check
        samples[family], counts[family] = sample_shapes(search, SEEDS[family])
        print(f"{family}: rebuilt control, selected {len(samples[family])} sized Sobol shapes", flush=True)

    stowage_angles, deployment_angles, extra = SOLVE_ANGLES, None, {}
    lifted_checks = []
    for round_id in (1, 2):
        for family in SEEDS:
            search = enclosure_search(family, stowage_angles, deployment_angles)
            control = controls[family]
            starts = {control["x"]: "saved_control"}
            checked = {control["x"]: (control, "saved_control")}
            if family == "nonuniform" and best.get("uniform"):
                x = (*best["uniform"][0]["x"], 0.0)
                starts[x] = "verified_uniform_at_delta_zero"
                paired = verify(x, search)
                lifted_checks.append({"round": round_id, **paired})
                checked[x] = (paired, "verified_uniform_at_delta_zero")
            if family in extra:
                starts.setdefault(extra[family]["x"], "off_grid_candidate")
            if family in best:
                prior = best[family][0]
                starts.setdefault(prior["x"], "previous_verified_winner")
                checked.setdefault(prior["x"], (prior, prior["source"]))
            result = run_round(search, samples[family], starts, checked)
            cases[family].append(result)
            winner = result["winner"]
            if winner and (family not in best or winner["search_footprint_cm2"] < best[family][0]["search_footprint_cm2"]):
                best[family] = (winner, search)
            print(f"{family} round {round_id}: "
                  f"{winner['search_footprint_cm2'] if winner else 'unresolved'}; "
                  f"{result['local_geometry_evaluations']} new local geometries", flush=True)
        extra = {f: cases[f][-1]["refinement_trigger"] for f in SEEDS if cases[f][-1]["refinement_trigger"]}
        if not extra or round_id == 2:
            break
        # Give both families the same extra round with any new interior angle(s).
        stowage_angles = tuple(sorted(set(SOLVE_ANGLES) | {
            t["gamma_degrees"] for t in extra.values() if t["window"] == "stowage"}))
        deployment_angles = tuple(sorted(set(enclosure_search("uniform").config.deployment_gammas) | {
            t["gamma_radians"] for t in extra.values() if t["window"] == "deployment"}))

    rows = []
    for family in SEEDS:
        control = verified_record(controls[family], "saved_control", enclosure_search(family))
        rows.append({"family": family, "stage": "before", **control})
        if family in best:
            winner, search = best[family]
            rows.append({"family": family, "stage": "after", **verified_record(winner, winner["source"], search)})
        else:
            rows.append(dict.fromkeys(rows[-1]) | {"family": family, "stage": "after", "status": "unresolved"})

    def saving(stage):
        uniform, adjusted = (r["footprint_cm2"] for r in rows if r["stage"] == stage)
        return 100 * (1 - adjusted / uniform) if uniform is not None and adjusted is not None else None

    before, after = saving("before"), saving("after")
    return {
        "input_revision": SOURCE_COMMIT, "input_sha256": hashes, "upstream_revision": UPSTREAM_COMMIT,
        "search_budget_per_family_per_round": {"sobol_draws": SOBOL_COUNT, "starts": START_LIMIT,
                                              "new_local_geometries": LOCAL_LIMIT},
        "sampling": counts, "controls": controls, "cases": cases, "uniform_at_delta_zero": lifted_checks,
        "winners": {f: best[f][0] for f in best}, "results": rows,
        "original_saving_percent": before, "redesigned_saving_percent": after,
        "saving_change_percentage_points": after - before if after is not None else None,
        "wall_seconds": time.perf_counter() - started,
    }


def main():
    from .enclosure_redesign_outputs import save

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    save(run_study(), args.output_dir)


if __name__ == "__main__":
    main()
