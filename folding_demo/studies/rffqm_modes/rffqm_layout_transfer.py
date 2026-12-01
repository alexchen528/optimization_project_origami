"""Matched-effort coverage-floor audit and 4×6 folding-mode transfer study."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from shlex import quote
import time

import numpy as np
from scipy.stats import qmc

from folding_demo.coverage_epigraph import sample_coverages, solve_coverage
from .rffqm_boundary_followup import config_for, mode_key
from .rffqm_general_boundary import compatible_start, search_job
from .rffqm_layout_transfer_inputs import audit_controls, layout_configs, load_inputs, measure_seed, rectangular_pilot, replay_job
from .rffqm_layout_transfer_outputs import save
from .rffqm_mode_coverage import coverage, design_key, footprint, passing_at, seed_score, unique

OUTPUT = Path("outputs/rffqm_layout_transfer")
FLOORS = (.45, .50)
SEED = 816433
EVALUATIONS_PER_START = 1200
MAX_ATTEMPTS = 64
FINALISTS = 4
RETRY_BUDGET = 1200
FALLBACK_STARTS = 4
FALLBACK_PER_START = 1400


def case_label(columns, mode, floor):
    return f"4x{columns}_{mode}_{round(100*floor)}"


def centers_for(mode, floor, incumbent):
    exact = []
    if incumbent:
        exact.append({**incumbent["design"], "seed_source": "verified_incumbent_or_neighbor"})
    quality = sorted(mode["seeds"], key=lambda p: seed_score(p, floor))
    best_violation = quality[0]["engineering_violation"]
    # Include promising boundary assignments, then additional distinct shapes
    # from the same assignment. Do not retrace a poor assignment for diversity.
    representative = {}
    for p in quality:
        if p["engineering_violation"] <= best_violation + .35:
            representative.setdefault(tuple(p["boundary_signs"]), p)
    lifted = [p for p in quality if p.get("insert_after") is not None and "pilot_index" not in p]
    pilot = [{**p, "seed_source": "extended_4x4" if p in lifted else "compatible_pilot"}
             for p in unique([quality[0], *lifted[:2], *list(representative.values())[:3], *quality[:5]])]
    return unique(exact + pilot)[:7]


def case_state(mode, floor, verified, seed, budget, max_attempts):
    incumbent = min(passing_at(verified, floor), key=footprint, default=None)
    if incumbent is None:
        incumbent = max(verified, key=coverage, default=None)
    _, guarded = layout_configs(mode["columns"], floor)
    centers = centers_for(mode, floor, incumbent)
    lo, hi = np.asarray(guarded.bounds).T
    draws = qmc.Sobol(d=len(lo), scramble=True, seed=seed).random_base2(int(np.ceil(np.log2(max_attempts))))
    return {"mode": mode["id"], "columns": mode["columns"], "floor": floor,
            "label": case_label(mode["columns"], mode["id"], floor), "seed": seed,
            "budget": budget, "max_attempts": max_attempts, "centers": centers, "draws": draws,
            "lo": lo, "hi": hi, "guarded": guarded, "attempts": [], "runs": [], "keys": set(),
            "pool": {}, "starts_seen": set(), "checks": [], "refinements": []}


def next_start(case):
    i = len(case["attempts"])
    centers = case["centers"]
    center_index = (i//2 if i%2 == 0 else i//2+1) % len(centers)
    center = centers[center_index]
    guarded = case["guarded"]
    config = config_for(center, guarded)
    x = np.array(center["x"])
    if i % 2 == 0 and i//2 < len(centers):
        point = tuple(center["x"])
        details = []
        kind = center["seed_source"]
    else:
        index = i
        n_lengths = guarded.panel_rows+guarded.panel_columns
        radius = (index // len(centers)) % 4
        shift = np.r_[np.full(n_lengths,(.035,.09,.18,.32)[radius]),
                      np.full(len(x)-n_lengths,np.deg2rad((.4,1.2,2.8,5.)[radius]))]
        target = np.clip(x+shift*(2*case["draws"][index]-1),case["lo"],case["hi"])
        point, details = compatible_start(x, target, config)
        kind = "independent_sobol"
    p = {"x": point, "boundary_signs": config.boundary_signs, "interior_signs": config.interior_signs,
         "rotation_signs": config.rotation_signs}
    key = design_key(p)
    duplicate = key in case["starts_seen"]
    case["starts_seen"].add(key)
    case["attempts"].append({"id":i+1, "kind":kind, "design":p, "center_index":center_index,
                             "compatibility_trials":details, "skipped_duplicate":duplicate})
    return None if duplicate else (p, config)


def search_count(case):
    return sum(r["counts"]["distinct_design_evaluations"] for r in case["runs"])


def batch_limits(remaining, available):
    slots = min(available, 3, (remaining+EVALUATIONS_PER_START-1)//EVALUATIONS_PER_START)
    return [min(EVALUATIONS_PER_START,remaining-i*EVALUATIONS_PER_START) for i in range(slots)]


def collect(case, attempt, limit, result):
    pool, runs, keys = result
    p = attempt["design"]
    run = runs[0]
    run.update(seed_source=attempt["kind"], evaluation_limit=limit)
    case["runs"].append(run)
    case["keys"].update((tuple(p["boundary_signs"]), x) for x in keys)
    for x, found in pool.items():
        key = tuple(p["boundary_signs"]), x
        old = case["pool"].get(key)
        if old is not None:
            old["sobol_origins"].extend(found["sobol_origins"])
        else:
            case["pool"][key] = {**p, **found}


def fill_budgets(cases, executor):
    while True:
        queued = []
        for case in cases:
            remaining = case["budget"]-search_count(case)
            available = case["max_attempts"]-len(case["attempts"])
            for limit in batch_limits(remaining,available):
                start = next_start(case)
                if start:
                    p, config = start
                    attempt = case["attempts"][-1]
                    job = (case["label"], attempt["id"], p["x"], config, limit)
                    queued.append((case,attempt,limit,executor.submit(search_job,job)))
        if not queued:
            if any(search_count(c)<c["budget"] and len(c["attempts"])<c["max_attempts"] for c in cases):
                continue
            break
        for case,attempt,limit,future in queued:
            collect(case,attempt,limit,future.result())
    for case in cases:
        print(f"{case['label']}: {search_count(case)}/{case['budget']} geometry evaluations "
              f"from {len(case['runs'])} solves", flush=True)


def ranked_finalists(case, known):
    ordered = sorted(case["pool"].values(), key=lambda p:p["footprint"])
    # Keep the objective leader from as many independent starts as possible,
    # interleaved with separated near-leaders from the same starts.
    by_start, separated, scaled = {}, [], {}
    scale = np.asarray(case["hi"])-case["lo"]
    for p in ordered:
        if design_key(p) in known:
            continue
        for origin in p["sobol_origins"]:
            by_start.setdefault(origin["start_id"],p)
        x = np.asarray(p["x"])/scale
        signs = p["boundary_signs"]
        previous = scaled.setdefault(signs,[])
        if len(separated)<12 and all(np.max(np.abs(x-q))>3e-5 for q in previous):
            previous.append(x)
            separated.append(p)
    independent_ids = {a["id"] for a in case["attempts"] if a["kind"]=="independent_sobol"}
    independent = unique(p for start_id, p in by_start.items() if start_id in independent_ids)
    leaders = unique([*separated[:2],*independent[:2],*list(by_start.values())[:8],*separated])
    first = sorted(leaders[:FINALISTS],key=lambda p:p["footprint"])
    return first+sorted(leaders[FINALISTS:],key=lambda p:p["footprint"])


def verify_cases(cases, executor, verified):
    rankings = [ranked_finalists(c,{design_key(r["design"]) for r in verified[c["columns"],c["mode"]]}) for c in cases]
    for i in range(0, 2*FINALISTS, FINALISTS):
        jobs = []
        for case, ranked in zip(cases, rankings, strict=True):
            if i and any(r["verification"]["passed"] for r in case["checks"]):
                continue
            for j,p in enumerate(ranked[i:i+FINALISTS],i+1):
                label=f"{case['label']}_rank_{j}"
                job=(label,case["columns"],p,case["floor"],None)
                jobs.append((case,executor.submit(replay_job,job)))
        for case,future in jobs:
            result=future.result()
            case["checks"].append(result)
            if result["verification"]["passed"]:
                verified[case["columns"],case["mode"]].append(result)


def refine_cases(cases, executor, verified):
    jobs = []
    for case in cases:
        for r in case["checks"]:
            v = r["verification"]
            dense = v["dense_deployment"]
            worst = dense and dense["worst_violation"]
            if not worst or v["rejection_stage"] != "dense_deployment":
                continue
            p, gamma = r["design"], worst["activation_gamma_radians"]
            guarded = case["guarded"]
            if gamma in guarded.deployment_gammas:
                continue
            augmented = replace(guarded,deployment_gammas=tuple(sorted((*guarded.deployment_gammas,gamma))))
            label = f"{case['label']}_refinement"
            j = (label,1,p["x"],config_for(p,augmented),RETRY_BUDGET)
            jobs.append((case,worst,r["label"],p,executor.submit(search_job,j)))
            break
    for case,worst,source,p,future in jobs:
        pool,runs,_ = future.result()
        finalists = sorted(pool.values(),key=lambda p:p["footprint"])[:1]
        records = list(executor.map(replay_job,[(f"{case['label']}_refinement",case["columns"],
                         {**p,**f},case["floor"],None) for f in finalists]))
        case["refinements"].append({"trigger":worst,"source":source,"run":runs[0],"checks":records})
        verified[case["columns"],case["mode"]].extend(r for r in records if r["verification"]["passed"])


def fallback_job(job):
    p, config = job
    run, archive = solve_coverage(config_for(p,config),p["x"],{},FALLBACK_PER_START)
    ranked = sorted(((-min(sample_coverages(m)),x) for x,m in archive.items() if m["numerically_feasible"]))
    candidates = [{**p,"x":x,"guarded_coverage":-value} for value,x in ranked[:1]]
    return run, candidates


def maximize_unresolved(modes, executor, verified):
    rectangular = [m for m in modes if m["columns"]==6]
    passing = lambda m: passing_at(verified[6,m["id"]],.50)
    selected = [m for m in rectangular if not passing(m)]
    results = []
    for mode in selected:
        label = f"4x6_{mode['id']}_max_coverage"
        records = verified[6,mode["id"]]
        incumbent = max(records,key=coverage,default=None)
        centers = centers_for(mode,.50,incumbent)[:FALLBACK_STARTS]
        _, guarded = layout_configs(6)
        runs, results_to_verify = [], []
        for i,(run,points) in enumerate(executor.map(fallback_job,[(p,guarded) for p in centers]),1):
            runs.append(run)
            results_to_verify.extend((f"{label}_{i}",6,p,None,None) for p in points)
        checks=list(executor.map(replay_job,results_to_verify))
        found=[r for r in checks if r["verification"]["passed"]]
        records.extend(found)
        winner=max(records,key=coverage,default=None)
        results.append({"mode":mode["id"],"label":label,"starts":centers,"runs":runs,"checks":checks,
                        "best_verified":winner["label"] if winner else None})
    return results


def modes_from(warm, groups, executor):
    modes = []
    for mode, points in warm.items():
        seeds=[p for p in executor.map(measure_seed,[(p,4) for p in unique(points)],chunksize=4) if p["failure"] is None]
        modes.append({"columns":4,"id":mode,"seeds":seeds})
    modes.extend({"columns":6,"id":("A" if i==0 else f"T{i}"),"seeds":group} for i,group in enumerate(groups))
    return modes


def freeze(case, verified):
    records = passing_at(verified[case["columns"],case["mode"]],case["floor"])
    ordered=sorted(records,key=footprint)
    return {**{k:case[k] for k in ("mode","columns","floor","label","seed","budget","max_attempts",
                                    "centers","attempts","runs","refinements","checks")},
            "search_evaluations":search_count(case), "cross_start_unique_evaluations":len(case["keys"]),
            "compatibility_setup_evaluations":sum(len(a["compatibility_trials"]) for a in case["attempts"]),
            "guarded_candidate_count":len(case["pool"]),
            "best_guarded":min(case["pool"].values(),key=lambda p:p["footprint"],default=None),
            "eligible_verified_labels":[r["label"] for r in ordered],
            "winner":ordered[0]["label"] if ordered else None}


def run(output, workers, evaluations, max_attempts):
    started = time.perf_counter()
    controls,warm,crossing,span,provenance=load_inputs()
    with ProcessPoolExecutor(workers) as executor:
        replay=audit_controls(controls,crossing,span,executor)
        pilot,groups=rectangular_pilot(replay,executor)
        modes=modes_from(warm,groups,executor)
        verified={(m["columns"],m["id"]):[] for m in modes}
        for (name,floor) in controls:
            r=replay[f"saved_{name}_{int(100*floor)}"]
            records=verified[4,name]
            if all(r["label"]!=p["label"] for p in records):
                records.append(r)
        verified[6,"A"].append(replay["saved_46_span"])
        cases=[]
        for wave,floor in enumerate(FLOORS):
            current=[case_state(m,floor,verified[m["columns"],m["id"]],SEED+100*wave+i,evaluations,max_attempts)
                     for i,m in enumerate(modes)]
            fill_budgets(current,executor)
            verify_cases(current,executor,verified)
            refine_cases(current,executor,verified)
            cases.extend(current)
        fallback=maximize_unresolved(modes,executor,verified)
    command=("conda run --no-capture-output -n origami python -m folding_demo.rffqm_layout_transfer "
             f"--workers {workers} --evaluations {evaluations} --max-attempts {max_attempts} "
             f"--output-dir {quote(str(output))}")
    report={"provenance":provenance,"pilot":pilot,"replays":replay,"command":command,
            "settings":{"search_seed":SEED,"search_cap_per_start":EVALUATIONS_PER_START,
                        "fallback_cap_per_start":FALLBACK_PER_START,"refinement_cap":RETRY_BUDGET,
                        "mode_signatures":{f"4x{m['columns']}_{m['id']}":mode_key(m["seeds"][0]) for m in modes}},
            "cells":[freeze(c,verified) for c in cases],"max_coverage_fallback":fallback,
            "verified_by_mode":{f"4x{c}_{m}":rows for (c,m),rows in verified.items()},
            "elapsed_seconds":time.perf_counter()-started}
    save(report,output)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=OUTPUT)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--evaluations",type=int,default=8000,help="Actual geometry evaluation target per mode and floor.")
    parser.add_argument("--max-attempts",type=int,default=MAX_ATTEMPTS)
    args=parser.parse_args()
    if min(args.evaluations,args.max_attempts,args.workers)<1:
        parser.error("Positive search settings are required")
    run(args.output_dir,args.workers,args.evaluations,args.max_attempts)


if __name__ == "__main__":
    main()
