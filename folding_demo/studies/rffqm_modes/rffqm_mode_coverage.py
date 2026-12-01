"""Folded-footprint trade-offs at set coverage floors on general RFFQM modes."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.stats import qmc

from folding_demo.studies.layout_coverage.deployed_coverage_study import missed_activation
from folding_demo.evaluate import evaluate_design
from folding_demo.studies.miura.final_baseline_audit import RELATIVE_GUARD
from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from .rffqm_boundary_followup import config_for, mode_key, verified_area
from .rffqm_general_boundary import compatible_start, general_configs, search_job, shortlist
from folding_demo.rffqm_refined_verification import verify_refined

REVISION = "271f30c6b0e4476307f461861fc8f4b77eb12935"
FOLLOWUP = Path("outputs/rffqm_boundary_followup/verification.json")
PILOT = Path("outputs/rffqm_general_boundary/verification.json")
OUTPUT = Path("outputs/rffqm_mode_coverage")
TARGET = (4., 3.)
FLOORS = (.40, .45, .50, .53)
SEED = 241731
PRIMARY_STARTS = 8
PRIMARY_BUDGET = 1600
EXTRA_STARTS = 5
EXTRA_BUDGET = 1200
EXTRA_MODES = 4
MAX_FINALISTS = 6
RETRY_STARTS = 2
RETRY_ROUNDS = 2
RECOVERY_WINDOW_CM2 = .05


def read_sources():
    sources = {}
    objects = []
    for path in (FOLLOWUP, PILOT):
        raw = (REPOSITORY_ROOT / path).read_bytes()
        pinned = subprocess.check_output(["git", "show", f"{REVISION}:{path.as_posix()}"], cwd=REPOSITORY_ROOT)
        if raw != pinned:
            raise ValueError(f"{path} differs from the pinned revision")
        sources[str(path)] = hashlib.sha256(raw).hexdigest()
        objects.append(json.loads(raw))
    return (*objects, {"revision": REVISION, "sha256": sources})


def design_key(point):
    return tuple(point["boundary_signs"]), tuple(point["x"])


def unique(points):
    seen = {}
    for point in points:
        seen.setdefault(design_key(point), point)
    return list(seen.values())


def coverage_configs(floor, angles=None):
    original, guarded = general_configs()
    grid = {"deployment_gammas": angles} if angles is not None else {}
    return (replace(original, coverage_target=TARGET, min_coverage=floor, **grid),
            replace(guarded, coverage_target=TARGET, min_coverage=floor*(1+RELATIVE_GUARD), **grid))


def read_controls(followup, executor):
    winners = {m["mode"]: m for m in followup["modes"] if m["mode"] in ("A", "B2")}
    base = general_configs()[0]
    jobs = [(k, m["winner"]["design"], base) for k,m in winners.items()]
    controls = {c["label"]: c for c in executor.map(verify_job, jobs)}
    for label, control in controls.items():
        prior = winners[label]["winner"]["verification"]
        rebuilt = control["verification"]
        if not rebuilt["passed"] or rebuilt["stage_reached"] != prior["stage_reached"]:
            raise RuntimeError(f"{label} failed the control replay")
        for key in ("standard", "near"):
            if rebuilt[key]["status"] != prior[key]["status"]:
                raise RuntimeError(f"{label} did not reproduce its {key} screen")
        np.testing.assert_allclose(
            [footprint(control), rebuilt["evaluation"]["measurements"]["material_area"],
             *[rebuilt["dense_deployment"][k]["value"] for k in ("worst_width", "worst_length", "worst_coverage")]],
            [verified_area(winners[label]["winner"]), prior["evaluation"]["measurements"]["material_area"],
             *[prior["dense_deployment"][k]["value"] for k in ("worst_width", "worst_length", "worst_coverage")]],
            rtol=0, atol=1e-8)
        print(f"{label} control verified at {footprint(control):.8f} cm² and {100*coverage(control):.5f}%", flush=True)
    return controls


def verify_job(job):
    label, p, original = job
    v = verify_refined(p["x"], config_for(p, original))
    return {"label": label, "design": p, "verification": v}


def footprint(record):
    return verified_area(record)


def coverage(record):
    return record["verification"]["dense_deployment"]["worst_coverage"]["value"]


def measure_pilot(point):
    config = config_for(point, replace(general_configs()[0], coverage_target=TARGET))
    row = evaluate_design(point["x"], config)
    if not row["geometry_valid"]:
        return None
    m = row["measurements"]
    return {**point, "engineering_violation": row["max_normalized_violation"],
            "solve_grid_coverage": min(s["coverage"] for s in m["deployment_samples"]),
            "footprint": m["folded"]["projected_rectangle_area"], "sheet_area": m["material_area"]}


def seed_score(p, floor):
    shortfall = max(0., 1-p["solve_grid_coverage"]/floor)
    return (max(shortfall, p["engineering_violation"]), shortfall, p["engineering_violation"], p["footprint"])


def choose_extra(groups, controls):
    blocked = {mode_key(c["design"]) for c in controls.values()}
    quality = lambda group: min(seed_score(p, .50) for p in group[1])
    ranked = sorted(((k, ps) for k, ps in groups.items() if k not in blocked), key=quality)
    chosen, remaining = ranked[:2], ranked[2:14]
    while remaining and len(chosen) < EXTRA_MODES:
        def distance(group):
            senses = group[0][1]
            return min(sum(a != b for a,b in zip(senses, k[1], strict=True)) for k,_ in chosen)
        i = max(range(len(remaining)), key=lambda j: (distance(remaining[j]), -j))
        chosen.append(remaining.pop(i))
    return chosen


def pilot_groups(saved, executor):
    groups = {}
    for p in executor.map(measure_pilot, saved["pilot"]["candidates"], chunksize=8):
        if p:
            groups.setdefault(mode_key(p), []).append(p)
    return groups


def candidate_seed(p, source):
    return {**p, "seed_source": source}


def scaled_seed(p, guarded):
    """Try an in-bounds scaling of a saved shape with material slack."""
    conf = config_for(p, guarded)
    e = evaluate_design(p["x"], conf)
    if not e["geometry_valid"]:
        return None
    area = e["measurements"]["material_area"]
    x = np.array(p["x"])
    maximum = min(np.sqrt(guarded.max_material_area/area), 2./x[:8].max())*.99999
    if maximum <= 1.0001:
        return None
    options = []
    for fraction in (.45, .75, 1.):
        target = tuple(np.r_[x[:8]*(1+fraction*(maximum-1)), x[8:]])
        row = evaluate_design(target, conf)
        if row["geometry_valid"]:
            options.append((row["max_normalized_violation"], target))
    if options:
        return {**p, "x": min(options)[1], "seed_source": "scaled_control"}
    return None


def starts_for_cell(guarded, floor, mode, n, seed, *, adjacent=None):
    pilot = sorted(mode["pilot"], key=lambda p: seed_score(p, floor))
    control = mode.get("control")
    available = []
    if adjacent:
        available.append(candidate_seed(adjacent, "adjacent_floor"))
    if control:
        available.append(candidate_seed(control["design"], "verified_control"))
        scaled = scaled_seed(control["design"], guarded)
        if scaled:
            available.append(scaled)
    assignments = set()
    for p in pilot:
        key = tuple(p["boundary_signs"])
        if key not in assignments:
            available.append(candidate_seed(p, "pilot"))
            assignments.add(key)
        if len(assignments) == 3:
            break
    available = unique(available)
    starts = available[:max(1, n-3)]
    centers = unique(available[:max(3, len(starts))])
    lo, hi = np.array(guarded.bounds).T
    for i,u in enumerate(qmc.Sobol(d=26, scramble=True, seed=seed).random_base2(4)):
        if len(starts) >= n:
            break
        center = centers[i % len(centers)]
        x = np.asarray(center["x"])
        radius = np.r_[np.full(8, .075 if i < 6 else .16), np.full(18, np.deg2rad(1.5 if i < 6 else 3))]
        perturbed, attempts = compatible_start(x, np.clip(x+radius*(2*u-1), lo, hi), config_for(center, guarded))
        trial = {**center, "x": perturbed, "seed_source": "independent_sobol", "compatibility_attempts": attempts}
        if design_key(trial) not in {design_key(p) for p in starts}:
            starts.append(trial)
    # Compatible centres that fall outside the floor can still seed SLSQP.
    if len(starts) < n:
        starts.extend(p for p in available if design_key(p) not in {design_key(s) for s in starts})
    if len(starts) < n:
        raise RuntimeError(f"Found only {len(starts)} compatible starts in {mode['id']} at {floor}")
    return starts[:n]


def prepare_jobs(label, starts, guarded, budget):
    return [(label, i, p["x"], config_for(p, guarded), budget) for i, p in enumerate(starts, 1)]


def collect_candidates(starts, search):
    groups, owners, runs, keys = {}, {}, [], set()
    for start, (pool, run, unique_evals) in zip(starts, search, strict=True):
        signs = tuple(start["boundary_signs"])
        for x,p in pool.items():
            full = {**p, **{k: start[k] for k in ("boundary_signs", "interior_signs", "rotation_signs")}}
            bucket = groups.setdefault(signs, {})
            if x in bucket:
                bucket[x]["sobol_origins"].extend(p["sobol_origins"])
            else:
                bucket[x] = full
        run[0]["seed_source"] = start["seed_source"]
        runs.extend(run)
        keys.update((signs,x) for x in unique_evals)
    combined = sorted([p for g in groups.values() for p in shortlist(g, 16).values()],
                      key=lambda t: t["footprint"])
    # Include early objective ranks and then another geometry from distinct starts.
    for p in combined:
        for owner in p["sobol_origins"]:
            owners.setdefault(owner["start_id"], p)
    ranked = unique(combined[:3]+list(owners.values())+combined)[:MAX_FINALISTS]
    ranked.sort(key=lambda p: p["footprint"])
    return ranked, runs, len(keys), combined[0] if combined else None


def passing_at(records, floor):
    return [r for r in records if r["verification"]["passed"] and coverage(r) >= floor]


def render_rounds(specs, executor, verified):
    """Run a wave of requested cases, splitting each case across the same pool."""
    jobs = [job for s in specs for job in prepare_jobs(s["label"], s["starts"], s["guarded"], s["budget"])]
    outputs = iter(executor.map(search_job, jobs))
    verify = []
    for spec in specs:
        ranked, runs, evaluations, best = collect_candidates(spec["starts"], [next(outputs) for _ in spec["starts"]])
        spec.update(runs=runs, unique_evaluations=evaluations, numerical_best=best,
                    ranked=ranked, checks=[], postponed=[])
        floor, mode = spec["floor"], spec["mode"]
        incumbents = passing_at(verified[mode], floor)
        cap = min((footprint(v) for v in incumbents), default=np.inf)
        exact = {design_key(p["design"]) for p in incumbents}
        for i,p in enumerate(ranked, 1):
            if design_key(p) in exact:
                continue
            label = f"{spec['label']}_final_{i}"
            job = (label, p, spec["original"])
            if CM**2*p["footprint"] <= cap + RECOVERY_WINDOW_CM2:
                verify.append((spec, job))
            else:
                spec["postponed"].append(label)
    for (spec,_), r in zip(verify, executor.map(verify_job, [job for _,job in verify]), strict=True):
        spec["checks"].append(r)
        if r["verification"]["passed"]:
            verified[spec["mode"]].append(r)
            print(f"{r['label']}: verified {footprint(r):.6f} cm²", flush=True)
        else:
            print(f"{r['label']}: {r['verification']['rejection_stage']}", flush=True)
    for s in specs:
        del s["original"], s["guarded"]


def adjacent_seed(cell, verified, mode):
    if cell is None:
        return None
    candidates = passing_at(verified[mode], cell["floor"])
    if candidates:
        return min(candidates, key=footprint)["design"]
    return cell["rounds"][-1]["numerical_best"]


def optimize_wave(modes, floor, results, verified, executor, offset):
    specs, cells = [], []
    for mode in modes:
        key = mode["id"]
        original, guarded = coverage_configs(floor)
        prior = next((c for c in reversed(results) if c["mode"] == key), None)
        seed = SEED + offset*31+mode["seed_offset"]
        starts = starts_for_cell(guarded, floor, mode, mode["starts"], seed,
                                 adjacent=adjacent_seed(prior, verified, key))
        label = f"{key}_{round(100*floor)}"
        first = {"label": label, "mode": key, "floor": floor, "starts": starts,
                 "budget": mode["budget"], "original": original, "guarded": guarded,
                 "solve_angles": original.deployment_gammas}
        specs.append(first)
        cells.append({"mode": key, "floor": floor, "rounds": [first]})
    render_rounds(specs, executor, verified)
    for round_index in range(1, RETRY_ROUNDS+1):
        retry = []
        for cell in cells:
            last = cell["rounds"][-1]
            missed = missed_activation([r["verification"] for r in last["checks"]], last["solve_angles"])
            if not missed:
                continue
            victim = next(r for r in last["checks"] if r["verification"]["dense_deployment"]
                          and r["verification"]["dense_deployment"]["worst_coverage"] == missed)
            angles = tuple(sorted((*last["solve_angles"], missed["activation_gamma_radians"])))
            original, guarded = coverage_configs(floor, angles)
            other = min(passing_at(verified[cell["mode"]], floor), key=footprint, default=None)
            centers = [candidate_seed(victim["design"], "missed_minimum")]
            centers.append(candidate_seed(other["design"] if other else last["starts"][0], "retry_warmstart"))
            round_data = {"label": f"{cell['mode']}_{round(100*floor)}_retry_{round_index}", "mode": cell["mode"],
                          "floor": floor, "starts": centers[:RETRY_STARTS], "budget": last["budget"],
                          "original": original, "guarded": guarded, "solve_angles": angles, "trigger": missed,
                          "missed_candidate": victim["label"]}
            cell["rounds"].append(round_data)
            retry.append(round_data)
        if not retry:
            break
        render_rounds(retry, executor, verified)
    results.extend(cells)


def run(output, workers, primary_budget, extra_budget):
    from .rffqm_mode_coverage_outputs import OUTPUT_NAMES, save

    t0 = time.perf_counter()
    protect_inputs(output, OUTPUT_NAMES, (REPOSITORY_ROOT/FOLLOWUP, REPOSITORY_ROOT/PILOT))
    followup, pilot, provenance = read_sources()
    with ProcessPoolExecutor(max_workers=workers) as executor:
        controls = read_controls(followup, executor)
        groups = pilot_groups(pilot, executor)
        extra = choose_extra(groups, controls)
        modes = [{"id": k, "control": c, "pilot": groups[mode_key(c["design"])],
                  "starts": PRIMARY_STARTS, "budget": primary_budget, "seed_offset": i}
                 for i,(k,c) in enumerate(controls.items())]
        alternates = [{"id": f"P{i+1}", "pilot": ps, "starts": EXTRA_STARTS, "budget": extra_budget,
                       "seed_offset": i+2} for i,(_,ps) in enumerate(extra)]
        verified = {m["id"]: [m["control"]] if "control" in m else [] for m in modes+alternates}
        cells = []
        for i,floor in enumerate(FLOORS):
            optimize_wave(modes + (alternates if floor == .50 else []), floor, cells, verified, executor, i)
        remaining = [m for m in alternates if passing_at(verified[m["id"]], .50)]
        for i,floor in enumerate(f for f in FLOORS if f != .50):
            if remaining:
                optimize_wave(remaining, floor, cells, verified, executor, i+len(FLOORS))
    for c in cells:
        pool = passing_at(verified[c["mode"]], c["floor"])
        c["eligible_verified_labels"] = [r["label"] for r in pool]
        c["winner"] = min(pool, key=footprint)["label"] if pool else None
    selected = [{"id": m["id"], "mode": mode_key(m["pilot"][0]),
                 "pilot_count": len(m["pilot"]), "top_pilot_score_at_50": min(seed_score(p,.50) for p in m["pilot"])}
                for m in modes+alternates]
    command = ("conda run --no-capture-output -n origami python -m folding_demo.rffqm_mode_coverage "
               f"--workers {workers} --primary-budget {primary_budget} --extra-budget {extra_budget}")
    save({"sources": provenance, "controls": controls, "pilot_geometry_count": sum(map(len, groups.values())),
          "pilot_modes": len(groups), "selected_modes": selected, "cells": cells, "verified_by_mode": verified,
          "command": command, "seed": SEED, "elapsed_seconds": time.perf_counter()-t0}, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    parser.add_argument("--primary-budget", type=int, default=PRIMARY_BUDGET)
    parser.add_argument("--extra-budget", type=int, default=EXTRA_BUDGET)
    args = parser.parse_args()
    if min(args.primary_budget, args.extra_budget) < 1:
        parser.error("per-start budgets must be positive")
    run(args.output_dir, args.workers, args.primary_budget, args.extra_budget)


if __name__ == "__main__":
    main()
