"""Sampled coverage maximization at fixed folded-footprint caps for three Miura families."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import subprocess
import time

from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.coverage_epigraph import sample_coverages, solve_coverage
from .deployed_coverage_study import TARGET, coverage_search
from folding_demo.deployment import activation_grid
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.layout_search import promising_starts, reference_shapes, size_shape
from .width_material_study import HALF_WIDTH

FAMILIES = ("uniform", "nonuniform", "two_adjustments")
CAPS = (120., 150., 250., 450., None)
MATERIAL_CAP = 1075.
SOBOL_COUNT = 1024
SEEDS = (52721, 52722, 52723)
START_LIMIT = 12
LOCAL_LIMIT = 2400
TOL = 1e-11
SOURCE_COMMIT = "d1fada948404894f2f917921c4a5a96bc07616a2"
SOURCE_PATHS = ("outputs/deployed_coverage_study/report.json", "outputs/width_material_study/report.json")


def tradeoff_search(cap, family, angles=None):
    search = coverage_search(MATERIAL_CAP, family, angles=angles)
    if cap is not None:
        search.config = replace(search.config, max_folded_footprint=cap / 100)
        search.guarded = replace(search.guarded, max_folded_footprint=cap / 100 * (1 - RELATIVE_GUARD))
    return search


def sources():
    reports, inputs = [], {}
    for path in SOURCE_PATHS:
        raw = (REPOSITORY_ROOT / path).read_bytes()
        if raw != subprocess.check_output(["git", "show", f"{SOURCE_COMMIT}:{path}"], cwd=REPOSITORY_ROOT):
            raise ValueError(f"{path} differs from its committed version")
        inputs[path] = hashlib.sha256(raw).hexdigest()
        reports.append(json.loads(raw))
    coverage, width = reports
    base = {(c["family"], c["required_coverage"]): c["winner"] for c in coverage["cells"]
            if c["cap_cm2"] == MATERIAL_CAP}
    bulky_uniform = next(c for c in width["grid"] if c["width_cm"] == 44.25 and c["cap_cm2"] == MATERIAL_CAP)
    starts = {
        "uniform": [("saved_uniform_compact", base["uniform", .35]),
                    ("saved_uniform_36_5_percent", base["uniform", .365]),
                    ("saved_uniform_bulky", bulky_uniform["families"]["uniform"]["regions"]["large"])],
        "nonuniform": [("saved_98_11", base["nonuniform", .365]), ("saved_423_29", base["nonuniform", .38])],
    }
    starts["two_adjustments"] = starts["nonuniform"]
    return starts, {"commit": SOURCE_COMMIT, "sha256": inputs}


def lift(x, family):
    n = 3 + FAMILIES.index(family)
    return (*x, *(0.0,) * (n - len(x)))


def sampled_shapes(family, seed):
    cfg = tradeoff_search(None, family).guarded
    shapes, failures = reference_shapes(replace(cfg, coverage_target=None, enforce_panel_limits=False), SOBOL_COUNT, seed)
    scaled = []
    measured = 0
    for shape in shapes:
        row = size_shape(shape, cfg, HALF_WIDTH)
        e = evaluate_design(row["x"], cfg)
        measured += 1
        if e["geometry_valid"]:
            scaled.append({"x": row["x"], "sample": row["sample"], "source": "sobol",
                           "folded_footprint": e["measurements"]["folded"]["projected_rectangle_area"],
                           "base_violation": e["max_normalized_violation"],
                           "grid_minimum": min(sample_coverages(e))})
        else:
            failures.append({"sample": shape.sample, "phase": "scaled", "reason": e["failure_reason"]})
    return scaled, {"family": family, "seed": seed, "sobol_reference_geometry_evaluations": SOBOL_COUNT,
                    "scaled_geometry_evaluations": measured, "valid_scaled_designs": len(scaled),
                    "failures": failures}


def rank_samples(scaled, search):
    cap = search.guarded.max_folded_footprint
    rows = []
    for s in scaled:
        area_violation = s["folded_footprint"] / cap - 1 if cap is not None else 0.
        v = max(s["base_violation"], area_violation)
        rows.append({**s, "negative_coverage": -s["grid_minimum"], "max_normalized_violation": v,
                     "numerically_feasible": v <= search.guarded.feasibility_tolerance})
    return rows


def design_candidate(x, e, source):
    return {"x": x, "search_t": min(sample_coverages(e)),
            "search_footprint": e["measurements"]["folded"]["projected_rectangle_area"], "source": source}


def rank_candidates(search, pool, *, stop_for_refinement):
    """The solve-grid minimum bounds the dense minimum from above."""
    best, attempts, missed = None, [], None
    seen = set()
    for candidate in sorted(pool, key=lambda p: (-p["search_t"], p["search_footprint"])):
        x = candidate["x"]
        if x in seen:
            continue
        if best and candidate["search_t"] < best["worst_coverage"]["value"] - TOL:
            break
        seen.add(x)
        check = search.verify(x)
        attempts.append({**candidate, "check_id": check["check_id"], "passed": check["passed"]})
        if not check["passed"]:
            continue
        dense = check["dense_deployment"]["worst_coverage"]
        margin = dense["value"] - candidate["search_t"]
        attempts[-1]["signed_margin_to_t"] = margin
        gamma = dense["activation_gamma_radians"]
        if margin < -TOL and all(abs(gamma - g) > TOL for g in search.config.deployment_gammas):
            missed = {"activation": dense, "signed_margin_to_t": margin, "candidate": candidate}
        if not best or (dense["value"], -candidate["search_footprint"]) > (
            best["worst_coverage"]["value"], -best["folded_footprint"]
        ):
            best = {**search.winner(check, candidate["source"], len(attempts)),
                    "worst_coverage": dense, "search_t": candidate["search_t"], "signed_margin_to_t": margin,
                    "folded_footprint_margin": check["original_evaluation"]["constraint_margins"].get("folded_footprint")}
        if missed and stop_for_refinement:
            break
    return best, attempts, missed


def round_search(cap, family, scaled, transfers, angles, *, refinement=False):
    search = tradeoff_search(cap, family, angles)
    ranked = rank_samples(scaled, search)
    starts = {}
    for row in transfers:
        starts.setdefault(row["x"], row)
    for row in promising_starts(ranked, START_LIMIT, search.guarded.bounds, area_key="negative_coverage"):
        if len(starts) == START_LIMIT:
            break
        starts.setdefault(row["x"], row)
    if len(starts) > START_LIMIT:
        raise ValueError("More transfers than total start slots")

    # Shared exact cache prevents new geometry draws for t-only probes and
    # duplicate parameters between starts in this round.
    shared, origins, runs = {}, {}, []
    for i, start in enumerate(starts.values(), start=1):
        limit = (LOCAL_LIMIT - len(shared)) // (len(starts) + 1 - i)
        run, visited = solve_coverage(search.guarded, start["x"], shared, limit)
        runs.append({"id": i, "source": start["source"], **run})
        for x in visited:
            origins.setdefault(x, {"type": "slsqp_geometry", "start_id": i})
    pool = [design_candidate(x, e, origins[x]) for x, e in shared.items() if e["numerically_feasible"]]
    # Be explicit about transfers and sampled candidates verified at the target
    # original bounds, including valid witnesses between those bounds and the guard.
    transfers_checked = []
    for row in transfers:
        e = evaluate_design(row["x"], search.config)
        margins = {k: v for k, v in e.get("constraint_margins", {}).items() if not k.startswith("panel_")}
        eligible = bool(e["numerically_feasible"] and min(margins.values()) >= 0)
        transfers_checked.append({**row, "eligible_original_grid": eligible, "original_signed_requirement_margins": margins})
        if eligible:
            pool.append(design_candidate(row["x"], e, {"type": row["source"]}))
    if not refinement:
        pool.extend({"x": s["x"], "search_t": s["grid_minimum"], "search_footprint": s["folded_footprint"],
                     "source": {"type": "scaled_sobol", "sample": s["sample"]}} for s in ranked if s["numerically_feasible"])
    winner, attempts, missed = rank_candidates(search, pool, stop_for_refinement=not refinement)
    return {"winner": winner, "attempts": attempts, "missing_activation": missed,
            "solve_activation_radians": search.config.deployment_gammas, "runs": runs,
            "geometry_evaluations": len(shared), "invalid_geometry_evaluations": sum(not e["geometry_valid"] for e in shared.values()),
            "transfers": transfers_checked, "checks": list(search.checks.values()),
            "unique_pool_candidates": len({p["x"] for p in pool})}


def run_cell(cap, family, scaled, transfers):
    first = round_search(cap, family, scaled, transfers, None)
    rounds = [first]
    if first["missing_activation"]:
        miss = first["missing_activation"]
        gamma = miss["activation"]["activation_gamma_radians"]
        angles = tuple(sorted((*first["solve_activation_radians"], gamma)))
        second_starts = [*transfers, {"source": "off_grid_candidate", "x": miss["candidate"]["x"]}]
        rounds.append(round_search(cap, family, scaled, second_starts, angles, refinement=True))
    verified = [(r["winner"]["worst_coverage"]["value"], -r["winner"]["folded_footprint"], i)
                for i, r in enumerate(rounds) if r["winner"]]
    _, _, i = max(verified, default=(None, None, None))
    winner = {**rounds[i]["winner"], "round": i} if i is not None else None
    return {"cap_cm2": cap, "family": family, "rounds": rounds, "winner": winner}


def audit_saved(starts):
    audit = {}
    for name, saved in starts["nonuniform"]:
        search = tradeoff_search(None, "nonuniform")
        x = parameters_vector(saved["parameters"])
        check = search.verify(x)
        audit[name] = {"saved_footprint": saved["folded_footprint"], "parameters": saved["parameters"],
                       "check": check,
                       "folded_margin_cm2_by_cap": [{"cap_cm2": cap,
                                                    "margin_cm2": cap - 100 * check["original_evaluation"]["measurements"]["folded"]["projected_rectangle_area"]
                                                    if cap is not None else None}
                                                   for cap in CAPS]}
    return audit


def run_study(workers):
    started = time.perf_counter()
    saved, source = sources()
    with ProcessPoolExecutor(max_workers=workers) as executor:
        audit_job = executor.submit(audit_saved, saved)
        sample_jobs = {f: executor.submit(sampled_shapes, f, seed) for f, seed in zip(FAMILIES, SEEDS)}
        sampling = {f: j.result() for f, j in sample_jobs.items()}
        cells = {}
        for diagonal in range(len(FAMILIES) + len(CAPS) - 1):
            jobs = {}
            for i, family in enumerate(FAMILIES):
                j = diagonal - i
                if not 0 <= j < len(CAPS):
                    continue
                transfers = [{"source": label, "x": lift(parameters_vector(w["parameters"]), family)}
                             for label, w in saved[family]]
                neighbor = cells.get((i, j - 1))
                if neighbor and neighbor["winner"]:
                    transfers.append({"source": "neighboring_footprint_cap",
                                      "x": parameters_vector(neighbor["winner"]["parameters"])})
                for simpler in range(i):
                    w = cells[simpler, j]["winner"]
                    if w:
                        transfers.append({"source": f"verified_{FAMILIES[simpler]}",
                                          "x": lift(parameters_vector(w["parameters"]), family)})
                jobs[i, j] = executor.submit(run_cell, CAPS[j], family, sampling[family][0], transfers)
            for key, job in jobs.items():
                c = cells[key] = job.result()
                w = c["winner"]
                outcome = f"{100*w['worst_coverage']['value']:.5f}%" if w else "unresolved"
                print(f"{c['family']} at {c['cap_cm2']} cm²: {outcome} (rounds {len(c['rounds'])})", flush=True)
        audit = audit_job.result()
    return {"source": source, "material_cap_cm2": MATERIAL_CAP, "target_size_cm": [10*s for s in TARGET],
            "family_order": FAMILIES, "caps_cm2": CAPS,
            "budget": {"sobol_reference_shapes_per_family": SOBOL_COUNT, "start_limit_per_round": START_LIMIT,
                       "local_geometry_evaluation_limit_per_round": LOCAL_LIMIT, "off_grid_retries_max": 1},
            "sampling": [s[1] for s in sampling.values()], "saved_design_checks": audit,
            "verification_activation_radians": activation_grid(HALF_WIDTH, 401),
            "cells": [cells[key] for key in sorted(cells)], "elapsed_seconds": time.perf_counter() - started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/compactness_coverage_study"))
    args = parser.parse_args()
    if args.output_dir.resolve() in {Path(p).parent.resolve() for p in SOURCE_PATHS}:
        parser.error("Choose a separate experiment directory")
    report = run_study(args.workers)
    from .compactness_coverage_outputs import save_outputs
    save_outputs(report, args.output_dir)
    print(f"Saved study to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
