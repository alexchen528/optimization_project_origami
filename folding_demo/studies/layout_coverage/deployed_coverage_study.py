"""Optimize folded footprint subject to sampled deployment target coverage."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import subprocess
import time

import numpy as np

from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.deployment import activation_grid, check_deployment_window
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.layout_search import size_shape
from .layout_sweep import CAP, FAMILIES
from .width_material_study import HALF_WIDTH, region, sampling, search_pool, study_search, summarize_search

WIDTH_CM = 44.25
TARGET = (4.425, 3.0)
THRESHOLDS = (.35, .365, .38, .40)
SEEDS = (419620, 419621)
SOURCE_COMMIT = "27786e2a54d7742ed44e58829f7978bf4ac89498"
SOURCE_DIR = "outputs/width_material_study"
SCALING_CONTROL_EXPECTED = {"first_compact_uniform": .357, "original_nonuniform": .371}


def load_sources():
    """Read the unmodified width–material results, using the saved full-precision caps."""
    sources, raw = {}, {}
    for file in ("compact_recovery.csv", "report.json"):
        path = f"{SOURCE_DIR}/{file}"
        raw[file] = (REPOSITORY_ROOT / path).read_bytes()
        committed = subprocess.check_output(["git", "show", f"{SOURCE_COMMIT}:{path}"], cwd=REPOSITORY_ROOT)
        if raw[file] != committed:
            raise ValueError(f"{path} differs from the committed width–material result")
        sources[file] = hashlib.sha256(raw[file]).hexdigest()
    rows = list(csv.DictReader(io.StringIO(raw["compact_recovery.csv"].decode())))
    recovery = {float(r["smallest_tested_cap_with_compact_cm2"]) for r in rows
                if float(r["minimum_width_cm"]) == WIDTH_CM}
    if len(recovery) != 1:
        raise ValueError("Expected the same first tested compact recovery cap for both families")
    caps = (CAP * 100, recovery.pop(), 1075.0)
    saved = json.loads(raw["report.json"])
    cells = [c for c in saved["grid"] + saved["refinement"] if c["width_cm"] == WIDTH_CM]
    return caps, {c["cap_cm2"]: c["families"] for c in cells}, {"commit": SOURCE_COMMIT, "sha256": sources}


def coverage_search(cap, family, minimum=None, angles=None):
    search = study_search(WIDTH_CM, cap, family)
    updates = {"coverage_target": TARGET}
    if angles is not None:
        updates["deployment_gammas"] = angles
    search.config = replace(search.config, **updates, min_coverage=minimum)
    search.guarded = replace(search.guarded, **updates,
                             min_coverage=minimum * (1 + RELATIVE_GUARD) if minimum is not None else None)
    return search


def audit_controls(caps, saved):
    result = []
    for cap in caps:
        for family in FAMILIES:
            search = coverage_search(cap, family)
            w = saved[cap][family]["winner"]
            x = parameters_vector(w["parameters"])
            dense = check_deployment_window(x, search.config, HALF_WIDTH)
            expected = (SCALING_CONTROL_EXPECTED["original_nonuniform"] if cap == caps[0] and family == "nonuniform"
                        else SCALING_CONTROL_EXPECTED["first_compact_uniform"] if cap == caps[1] else None)
            result.append({"cap_cm2": cap, "family": family, "source": "saved_span_only_winner",
                           "region": region(x), "saved_winner": w, "dense_deployment": dense,
                           "expected_approximate_fraction": expected,
                           "difference_from_scratch": dense["worst_coverage"]["value"] - expected
                           if expected is not None else None})
    return result


def saved_starts(cap, family, saved):
    choices = [("saved_span_only_control", cap, saved[cap][family]["winner"])]
    for name in ("compact", "large"):
        nearest = min((c for c, rows in saved.items() if rows[family]["regions"][name]),
                      key=lambda c: abs(c - cap))
        choices.append((f"saved_{name}", nearest, saved[nearest][family]["regions"][name]))
    return [{"source": label, "source_cap_cm2": source_cap, "x": parameters_vector(w["parameters"])}
            for label, source_cap, w in choices]


def measure_sized(search, shapes):
    """Use span sizing as the seed scale and measure target coverage at that scale."""
    sized = [size_shape(s, search.guarded, HALF_WIDTH) for s in shapes]
    for row in sized:
        e = evaluate_design(row["x"], search.guarded)
        if e["geometry_valid"]:
            row["coverage_grid_min"] = min(d["coverage"] for d in e["measurements"]["deployment_samples"])
    return [row for row in sized if "coverage_grid_min" in row]


def rank_sized(measurements, search):
    results = []
    for m in measurements:
        coverage_margin = m["coverage_grid_min"] / search.guarded.min_coverage - 1
        violation = max(m["max_normalized_violation"], -coverage_margin)
        results.append({**m, "max_normalized_violation": violation,
                        "numerically_feasible": violation <= search.guarded.feasibility_tolerance})
    return results


def missed_activation(checks, solve_angles):
    missed = []
    for check in checks:
        coverage = (check.get("dense_deployment") or {}).get("worst_coverage")
        if coverage and coverage["signed_margin"] < 0 and not any(
            abs(coverage["activation_gamma_radians"] - g) < 32 * np.finfo(float).eps for g in solve_angles
        ):
            missed.append(coverage)
    return min(missed, key=lambda c: c["signed_margin"], default=None)


def run_round(search, sized, starters, uniform_winner=None):
    pool, transfers, _ = search_pool(search, rank_sized(sized, search), starters)
    if uniform_winner:
        x = (*parameters_vector(uniform_winner["parameters"]), 0.0)
        pool.append((uniform_winner["folded_footprint"], x, {"source": "paired_uniform"}))
    winner, attempts = search.rank_pool(pool)
    compact, compact_attempts = winner, []
    if winner and region(parameters_vector(winner["parameters"])) != "compact":
        compact, compact_attempts = search.rank_pool([p for p in pool if region(p[1]) == "compact"])
    for result in (winner, compact):
        if result:
            check = search.checks[parameters_vector(result["parameters"])]
            result["worst_coverage"] = check["dense_deployment"]["worst_coverage"]
            result["region"] = region(parameters_vector(result["parameters"]))
    return {"solve_angles_radians": search.config.deployment_gammas, "winner": winner, "compact": compact,
            "unique_numerical_candidates": len({x for _, x, _ in pool}), "transfers": transfers,
            "ranked_attempts": attempts, "ranked_compact_attempts": compact_attempts, **summarize_search(search)}


def best_of_rounds(rounds, field):
    available = [(r[field]["folded_footprint"], i, r[field]) for i, r in enumerate(rounds) if r[field]]
    _, index, best = min(available, default=(None, None, None))
    return {**best, "round": index} if best else None


def run_cell(cap, family, threshold, shapes, sized, starters, uniform_winner=None):
    search = coverage_search(cap, family, threshold)
    first = run_round(search, sized, starters, uniform_winner)
    rounds = [first]
    missed = missed_activation(first["checks"], search.config.deployment_gammas)
    if missed:
        gamma = missed["activation_gamma_radians"]
        angles = tuple(sorted((*search.config.deployment_gammas, gamma)))
        retry = coverage_search(cap, family, threshold, angles)
        retry_sized = measure_sized(coverage_search(cap, family, angles=angles), shapes)
        transferred = list(starters)
        for w in (first["winner"], first["compact"]):
            if w:
                transferred.append({"source": "coarse_round_verified", "x": parameters_vector(w["parameters"])})
        for c in first["checks"]:
            if (c.get("dense_deployment") or {}).get("worst_coverage") == missed:
                transferred.append({"source": "missed_coverage_candidate", "x": parameters_vector(c["parameters"])})
                break
        rounds.append(run_round(retry, retry_sized, transferred, uniform_winner))
    return {"cap_cm2": cap, "family": family, "required_coverage": threshold, "rounds": rounds,
            "missed_coverage_trigger": missed,
            "winner": best_of_rounds(rounds, "winner"), "compact": best_of_rounds(rounds, "compact")}


def run_cap(cap, shapes_by_family, saved):
    sized = {f: measure_sized(coverage_search(cap, f), shapes_by_family[f]) for f in FAMILIES}
    seeds = {f: saved_starts(cap, f, saved) for f in FAMILIES}
    results = []
    warm = {f: [] for f in FAMILIES}
    for threshold in THRESHOLDS:
        uniform = None
        for f in FAMILIES:
            result = run_cell(cap, f, threshold, shapes_by_family[f], sized[f], [*seeds[f], *warm[f]], uniform)
            results.append(result)
            if f == "uniform":
                uniform = result["winner"]
            warm[f] = [{"source": f"previous_threshold_{label}", "source_coverage": threshold,
                        "x": parameters_vector(result[label]["parameters"])}
                       for label in ("winner", "compact") if result[label]]
            print(f"{cap:.6f} cm² | {100*threshold:g}% | {f}: "
                  f"{'verified' if result['winner'] else 'unresolved'} (rounds {len(result['rounds'])})", flush=True)
    return results


def run_study(workers):
    started = time.perf_counter()
    caps, saved, sources = load_sources()
    audit = audit_controls(caps, saved)
    for r in audit:
        c = r["dense_deployment"]["worst_coverage"]
        print(f"Saved {r['family']}, {r['cap_cm2']:.6f} cm²: {100*c['value']:.5f}% at "
              f"{c['activation_gamma_degrees']:g}°", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as executor:
        jobs = {f: executor.submit(sampling, f, seed) for f, seed in zip(FAMILIES, SEEDS)}
        measured = {f: job.result() for f, job in jobs.items()}
        shapes = {f: value[0] for f, value in measured.items()}
        jobs = [executor.submit(run_cap, cap, shapes, saved) for cap in caps]
        results = [cell for job in jobs for cell in job.result()]
    return {"source": sources, "target_size_cm": [10 * s for s in TARGET], "caps_cm2": caps,
            "coverage_thresholds": THRESHOLDS, "guard": RELATIVE_GUARD,
            "solve_activation_radians": activation_grid(HALF_WIDTH, 5),
            "verify_activation_radians": activation_grid(HALF_WIDTH, 401),
            "sampling": [value[1] for value in measured.values()], "audit": audit, "cells": results,
            "elapsed_seconds": time.perf_counter() - started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/deployed_coverage_study"))
    args = parser.parse_args()
    if args.output_dir.resolve() in {Path(p).resolve() for p in
                                    ("outputs/layout_sweep", "outputs/layout_verification", SOURCE_DIR)}:
        parser.error("Choose a separate experiment directory")
    report = run_study(args.workers)
    from .deployed_coverage_outputs import save_outputs
    save_outputs(report, args.output_dir)
    print(f"Saved coverage study to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
