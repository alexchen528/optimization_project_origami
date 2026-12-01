"""Flagged-state precision replays and a bounded expansion of the saved mode pilot."""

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

from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from .rffqm_design_space_outputs import write_csv
from .rffqm_general_boundary import compatible_start, general_configs, search_job, shortlist
from .rffqm_general_boundary_outputs import sign_string
from folding_demo.rffqm_precision import PRECISIONS
from folding_demo.rffqm_refined_verification import verify_refined


REVISION = "02f9436e1895f25de1f3e6f0c1ca13ecd2ee01e2"
SOURCE = Path("outputs/rffqm_general_boundary/verification.json")
OUTPUT = Path("outputs/rffqm_boundary_followup")
SEED = 254163
DEFAULT_EVALUATIONS = 2200
ALTERNATE_MODES = 10
NEW_ALTERNATE_MODES = 8
ALT_STARTS = 5
HISTORICAL_STARTS = 8
FINALISTS_PER_ALT = 4
FINALISTS_HISTORICAL = 8
RECOVERY_WINDOW_CM2 = .02
RECOVERY_STARTS = 2


def load_source():
    raw = (REPOSITORY_ROOT / SOURCE).read_bytes()
    expected = subprocess.check_output(["git", "show", f"{REVISION}:{SOURCE.as_posix()}"], cwd=REPOSITORY_ROOT)
    if raw != expected:
        raise ValueError("Saved pilot and finalist evidence differ from the pinned revision")
    return json.loads(raw), {"path": str(SOURCE), "revision": REVISION, "sha256": hashlib.sha256(raw).hexdigest()}


def candidate(search, check):
    config = search["original_config"]
    return {"x": tuple(check["x"]), "boundary_signs": tuple(config["boundary_signs"]),
            "interior_signs": tuple(config["interior_signs"]), "rotation_signs": tuple(config["rotation_signs"]),
            "prior_check_id": check["check_id"]}


def replay_points(evidence):
    searches = {r["family"]: r for r in evidence["searches"]}
    a = searches["A"]
    requests = [("A_verified", a, a["winner"]["check_id"], "passing"),
                ("A_85p565864", a, a["ranked_checks"][0]["check_id"], None)]
    for f in ("B1", "B2"):
        s = searches[f]
        requests += [(f"{f}_best", s, s["ranked_checks"][0]["check_id"], None),
                     (f"{f}_arccos", s, s["ranked_checks"][1]["check_id"], None)]
    b = searches["B7"]
    requests.append(("B7_crossing", b, b["ranked_checks"][0]["check_id"], "B7_crossing"))
    points = []
    for label, search, index, control in requests:
        q = next(c for c in search["checks"] if c["check_id"] == index)
        points.append((label, candidate(search, q), control))
    return points


def config_for(design, settings):
    return replace(settings, boundary_signs=tuple(design["boundary_signs"]),
                   interior_signs=tuple(design["interior_signs"]), rotation_signs=tuple(design["rotation_signs"]))


def verify_job(job):
    label, design, config, control = job
    result = verify_refined(design["x"], config_for(design, config), control=control)
    pass_status = "verified" if result["passed"] else result["rejection_stage"]
    print(f"{label}: {pass_status}", flush=True)
    return {"label": label, "design": design, "verification": result}


def mode_key(p):
    return tuple(p["interior_signs"]), tuple(p["rotation_signs"])


def select_modes(evidence, replays):
    historical = mode_key(replays["A_verified"]["design"])
    by_mode = {}
    for p in evidence["pilot"]["candidates"]:
        if tuple(p["rotation_signs"]) != historical[1]:
            by_mode.setdefault(mode_key(p), []).append(p)
    quality = lambda p: (p["violation"], p["footprint"], p["seed_index"])
    for points in by_mode.values():
        points.sort(key=quality)
    ranked = sorted(by_mode, key=lambda k: quality(by_mode[k][0]))
    fixed = [mode_key(replays[f"{known}_best"]["design"]) for known in ("B1", "B2")]
    selected = fixed + [k for k in ranked if k not in fixed][:4]
    remaining = [k for k in ranked if k not in selected]
    while remaining and len(selected) < ALTERNATE_MODES:
        # Prefer distinct measured physical hinge patterns over alpha/beta variants.
        def distance(k):
            return min(sum(a != b for a, b in zip(k[1], known[1], strict=True)) for known in selected)
        k = max(remaining, key=distance)
        selected.append(k)
        remaining.remove(k)
    prior = {mode_key(r["original_config"]) for r in evidence["searches"]}
    novel = [k for k in remaining if k not in prior]
    needed = max(0, NEW_ALTERNATE_MODES-sum(k not in prior for k in selected))
    for i in range(min(needed, len(novel))):
        if i < needed//2:
            k = novel[0]
        else:
            k = max(novel, key=lambda k: min(
                sum(a != b for a,b in zip(k[1], known[1], strict=True)) for known in selected))
        selected.append(k)
        novel.remove(k)
    return [(("B1", "B2")[i] if i < 2 else f"X{i-1}", by_mode[k]) for i, k in enumerate(selected)]


def make_starts(label, seeds, limit, guarded, seed_offset):
    draws = qmc.Sobol(d=26, scramble=True, seed=SEED+seed_offset).random_base2(3)
    configs = []
    lo, hi = np.asarray(guarded.bounds).T
    for i in range(limit):
        p = seeds[i % len(seeds)]
        config = config_for(p, guarded)
        center = np.asarray(p["x"], dtype=float)
        radius = np.r_[np.full(8, .045), np.full(18, np.deg2rad(.6))]
        target = center if i < len(seeds) else np.clip(center+radius*(2*draws[i]-1), lo, hi)
        x, attempts = compatible_start(center, target, config)
        configs.append({"mode": label, "start_id": i+1, "x": x, "config": config, "preparation": attempts,
                        "source": p.get("source", "pilot"), "pilot_seed_index": p.get("seed_index")})
    return configs


def alternate_seeds(points, saved):
    seeds = [{"source": "saved_finalist", **saved}] if saved else []
    assignments = {tuple(p["boundary_signs"]) for p in seeds}
    for p in points:
        key = tuple(p["boundary_signs"])
        if key not in assignments:
            seeds.append(p)
            assignments.add(key)
        if len(seeds) >= 3:
            break
    return seeds


def assemble_search(label, starts, searched, limit):
    """Keep exact keys separated by boundary assignment throughout ranking."""
    pools, distinct, runs = {}, set(), []
    for start, (pool, run, keys) in zip(starts, searched, strict=True):
        config = start["config"]
        signs = config.boundary_signs
        distinct.update((signs, key) for key in keys)
        for x, p in pool.items():
            joint = pools.setdefault(signs, {})
            if x in joint:
                joint[x]["sobol_origins"].extend(p["sobol_origins"])
            else:
                joint[x] = {**p, "boundary_signs": signs, "interior_signs": config.interior_signs,
                            "rotation_signs": config.rotation_signs}
        runs.extend(run)
    finalists = [p for pool in pools.values() for p in shortlist(pool, limit).values()]
    finalists.sort(key=lambda p: p["footprint"])
    values = [p["footprint"] for pool in pools.values() for p in pool.values()]
    return {"mode": label, "interior_signs": starts[0]["config"].interior_signs,
            "rotation_signs": starts[0]["config"].rotation_signs,
            "boundary_assignments": list(dict.fromkeys(s["config"].boundary_signs for s in starts)),
            "starts": [{k:v for k,v in s.items() if k != "config"} for s in starts], "runs": runs,
            "distinct_geometry_keys": len(distinct), "evaluations": sum(r["counts"]["distinct_design_evaluations"] for r in runs),
            "geometry_failures": sum(r["counts"]["geometry_failures"] for r in runs),
            "guarded_candidates": len(values), "best_guarded_footprint_cm2": CM**2 * min(values) if values else None,
            "finalists": finalists[:limit]}


def stage(check):
    v = check["verification"]
    return "verified" if v["passed"] else v.get("stage_reached", "original_constraints")


STAGES = ("search", "original_constraints", "path", "standard", "near", "verified")


def verified_area(record):
    return CM**2 * record["verification"]["evaluation"]["measurements"]["folded"]["projected_rectangle_area"]


def update_mode_outcomes(m, checks):
    m["furthest_stage"] = max((stage(r) for r in checks), default="search", key=STAGES.index)
    passing = sorted((r for r in checks if r["verification"]["passed"]), key=verified_area)
    m["winner"] = passing[0] if passing else None
    m["independent_recovery"] = None
    if passing:
        winner = passing[0]
        origins = {o["start_id"] for o in winner["design"].get("sobol_origins", [])}
        m["independent_recovery"] = next((p for p in passing[1:]
            if tuple(p["design"]["x"]) != tuple(winner["design"]["x"])
            and verified_area(p)-verified_area(winner) <= RECOVERY_WINDOW_CM2
            and bool({o["start_id"] for o in p["design"].get("sobol_origins", [])}-origins)), None)


def seek_recovery(modes, replay, original, guarded, executor, budget):
    historical = next(m for m in modes if m["mode"] == "A")
    alternate = min((m for m in modes if m["mode"] != "A" and m["winner"]),
                    key=lambda m: verified_area(m["winner"]), default=None)
    jobs, plans = [], []
    for i, m in enumerate((historical, alternate)):
        if not (m and m["winner"]) or m.get("recovery_runs") or m.get("independent_recovery"):
            continue
        p = m["winner"]["design"]
        config = config_for(p, guarded)
        center = np.asarray(p["x"], dtype=float)
        lo, hi = np.asarray(config.bounds).T
        draws = qmc.Sobol(d=26, scramble=True, seed=SEED+100+i).random_base2(3)
        starts = []
        for u in draws:
            radius = np.r_[np.full(8, .006), np.full(18, np.deg2rad(.15))]
            x, history = compatible_start(center, np.clip(center+radius*(2*u-1), lo, hi), config)
            if x != tuple(center):
                sid = len(m["starts"])+len(starts)+1
                starts.append({"mode": m["mode"], "start_id": sid, "x": x, "config": config,
                               "preparation": history, "source": "distinct_local_perturbation"})
            if len(starts) >= RECOVERY_STARTS:
                break
        plans.append((m, starts))
        jobs.extend((f"{m['mode']}_recovery", s["start_id"], s["x"], config, budget) for s in starts)
    searched = iter(executor.map(search_job, jobs))
    checks, pending = [], []
    for m, starts in plans:
        m["recovery_runs"], m["recovery_starts"] = [], []
        for s in starts:
            archive = assemble_search(m["mode"], [s], [next(searched)], 1)
            m["recovery_runs"].extend(archive["runs"])
            m["recovery_starts"].extend(archive["starts"])
            if archive["finalists"]:
                p = archive["finalists"][0]
                checks.append((f"{m['mode']}_recovery_final_{s['start_id']}", p, original, None))
                pending.append(m)
        m["recovery_checks"] = []
    for m, check in zip(pending, executor.map(verify_job, checks), strict=True):
        m["recovery_checks"].append(check)
    for m, _ in plans:
        inherited = [p for p in replay.values() if mode_key(p["design"]) == mode_key(m)]
        update_mode_outcomes(m, m["checks"]+m["recovery_checks"]+inherited)


def save(report, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / "verification.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    rows = []
    for mode in report["modes"]:
        rec = mode["winner"]
        recovered = mode.get("independent_recovery")
        flags = mode["checks"] + mode.get("recovery_checks", [])
        pass_labels = [x["label"] for x in flags if x["verification"]["passed"]]
        rows.append({"mode": mode["mode"], "interior_signs": sign_string(mode["interior_signs"]),
                     "signed_hinge_pattern": sign_string(mode["rotation_signs"]),
                     "boundary_assignments": " | ".join(map(sign_string, mode["boundary_assignments"])),
                     "starts": len(mode["starts"]), "evaluations": mode["evaluations"],
                     "distinct_geometry_keys": mode["distinct_geometry_keys"], "geometry_failures": mode["geometry_failures"],
                     "guarded_candidates": mode["guarded_candidates"], "best_guarded_cm2": mode["best_guarded_footprint_cm2"],
                     "recovery_starts": len(mode.get("recovery_starts", [])),
                     "recovery_evaluations": sum(r["counts"]["distinct_design_evaluations"]
                                                 for r in mode.get("recovery_runs", [])),
                     "finalists_checked": len(flags), "furthest_stage": mode["furthest_stage"],
                     "verified_footprint_cm2": verified_area(rec) if rec else None,
                     "winning_source": rec["label"] if rec else None,
                     "verified_checks": " | ".join(pass_labels),
                     "independent_recovery_cm2": verified_area(recovered) if recovered else None})
    write_csv(output / "per_mode.csv", rows)
    (output / "reproduce.txt").write_text(report["command"]+"\n", encoding="utf-8")


def run(output, workers, budget, *, resume=False):
    started = time.perf_counter()
    protect_inputs(output, ("verification.json", "per_mode.csv", "reproduce.txt"), (REPOSITORY_ROOT / SOURCE,))
    evidence, source = load_source()
    original, guarded = general_configs()
    completed = {}
    previous_seconds = 0
    replay = None
    if resume:
        prior = json.loads((output / "verification.json").read_text())
        if (prior["source"] != source or prior["evaluation_budget_per_start"] != budget
                or prior["search_seed"] != SEED or tuple(prior["digits"]) != PRECISIONS):
            raise ValueError("Saved stages use a different source, search seed, precision or budget")
        replay = prior["replays"]
        completed = {m["mode"]: m for m in prior["modes"]}
        previous_seconds = prior["elapsed_seconds"]
    with ProcessPoolExecutor(max_workers=workers) as executor:
        if replay is None:
            replay = {r["label"]: r for r in executor.map(
                verify_job, [(k, p, original, c) for k, p, c in replay_points(evidence)])}
        if not replay["A_verified"]["verification"]["passed"]:
            raise RuntimeError("Known passing control was not reproduced")
        print("Replays complete. Starting bounded mode expansion.", flush=True)
        starts = [make_starts("A", [replay["A_85p565864"]["design"], replay["A_verified"]["design"]],
                              HISTORICAL_STARTS, guarded, 0)]
        for index, (label, points) in enumerate(select_modes(evidence, replay), 1):
            saved = replay[f"{label}_best"]["design"] if label in ("B1", "B2") else None
            starts.append(make_starts(label, alternate_seeds(points, saved), ALT_STARTS, guarded, index))
        for group in starts:
            label = group[0]["mode"]
            if label in completed:
                saved_mode = completed[label]
                if mode_key(saved_mode) != mode_key(group[0]["config"].to_dict()):
                    raise ValueError(f"Saved mode {label} differs from the resumed plan")
                if [list(s["x"]) for s in group] != [s["x"] for s in saved_mode["starts"]]:
                    raise ValueError(f"Saved starts for {label} differ from the resumed plan")
        pending = [g for g in starts if g[0]["mode"] not in completed]
        tasks = [(s["mode"], s["start_id"], s["x"], s["config"], budget) for group in pending for s in group]
        searched = iter(executor.map(search_job, tasks))
        modes = [assemble_search(g[0]["mode"], g, [next(searched) for _ in g],
                                 FINALISTS_HISTORICAL if g[0]["mode"] == "A" else FINALISTS_PER_ALT) for g in pending]
        finals = [(f"{m['mode']}_final_{i}", p, original, None) for m in modes
                  for i, p in enumerate(m["finalists"], 1)]
        checked = iter(executor.map(verify_job, finals))
        for m in modes:
            m["checks"] = [next(checked) for _ in m["finalists"]]
            inherited = [r for r in replay.values() if mode_key(r["design"]) == mode_key(m)]
            update_mode_outcomes(m, m["checks"]+inherited)
            completed[m["mode"]] = m
        modes = [completed[g[0]["mode"]] for g in starts]
        seek_recovery(modes, replay, original, guarded, executor, budget)
    command = ("conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_followup "
               f"--workers {workers} --evaluations-per-start {budget}")
    report = {"source": source, "replays": replay, "modes": modes, "search_seed": SEED, "digits": PRECISIONS,
              "evaluation_budget_per_start": budget, "command": command,
              "elapsed_seconds": previous_seconds+time.perf_counter()-started}
    save(report, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    parser.add_argument("--evaluations-per-start", type=int, default=DEFAULT_EVALUATIONS)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--resume", action="store_true", help="Reuse completed modes with matching inputs and settings")
    args = parser.parse_args()
    if args.evaluations_per_start < 1:
        parser.error("evaluation budget must be positive")
    run(args.output_dir, args.workers, args.evaluations_per_start, resume=args.resume)


if __name__ == "__main__":
    main()
