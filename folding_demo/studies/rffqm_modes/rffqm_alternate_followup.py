"""Feasibility-first and collision-repair searches on three alternate 4×6 modes."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
import shlex
import time

import numpy as np
from scipy.stats import qmc

from folding_demo.evaluate import build_model, parameters_vector
from folding_demo.optimize import optimize_design
from folding_demo.output_paths import protect_inputs
from .rffqm_alternate_inputs import CONTROL_ANGLE, CONTROL_PAIR, SOURCE, audit_controls, read_archive, select_modes
from .rffqm_alternate_repair import (
    REPAIR_ROUNDS, candidate_screen, choose_targets, repair_config, verified_crossings, verify_job,
)
from .rffqm_boundary_followup import config_for, mode_key
from .rffqm_layout_transfer import next_start
from .rffqm_layout_transfer_inputs import layout_configs
from .rffqm_mode_coverage import coverage, design_key, footprint, unique

OUTPUT = Path("outputs/rffqm_alternate_followup")
FLOORS = (.40,.45,.475,.50)
SEED = 490811
DEFAULT_BUDGET = 3600
DEFAULT_REPAIR = 2400
EVALUATIONS_PER_START = 900
ATTEMPTS = 40
FINALISTS = 3
PRESCREEN_LIMIT = 18
DIVERSITY = .001
CHALLENGE_CM2 = .05


def solve_job(job):
    label, attempt, cfg, limit, objective = job
    result = optimize_design(replace(cfg,initial=attempt["design"]["x"]),
                             objective_metric=objective,evaluation_budget=limit)
    feasible, nearest = [], None
    ordered = sorted(
        (r for r in result["evaluation_trace"] if r["geometry_valid"]),
        key=lambda r:(r["max_normalized_violation"] if not r["numerically_feasible"] else 0.,
                      r[objective], r["evaluation_index"]),
    )
    scale = np.ptp(np.asarray(cfg.bounds),axis=1)
    distinct = []
    for e in ordered:
        x = parameters_vector(e["parameters"],cfg.variable_names)
        p = {**attempt["design"], "x":x, "start_id":attempt["id"], "start_kind":attempt["kind"],
             "independent":bool(attempt["compatibility_trials"] and
                                attempt["compatibility_trials"][-1]["fraction"]>0),
             "evaluation_index":e["evaluation_index"], "max_normalized_violation":e["max_normalized_violation"],
             "folded_footprint":e["folded_footprint"], "material_area":e["material_area"]}
        if "stowage_box_footprint" in e:
            p.update(stowage_box_footprint=e["stowage_box_footprint"], stowage_box_height=e["stowage_box_height"])
        if e["numerically_feasible"]:
            normalized = x/scale
            if len(distinct)<3 and all(np.max(abs(normalized-old))>DIVERSITY for old in distinct):
                distinct.append(normalized)
                feasible.append(p)
        elif nearest is None:
            nearest = p
    counts = result["search_evaluation_counts"]
    solver = {k:v for k,v in result["solver"].items() if k!="returned_point"}
    run = {"start_id":attempt["id"],"limit":limit,"counts":counts,"solver":solver,
           "feasible_candidates":feasible,"closest_infeasible":nearest,
           "elapsed_seconds":result["search_elapsed_seconds"]}
    print(f"{label} start {attempt['id']}: {counts['distinct_design_evaluations']} evaluations, "
          f"{counts['numerically_feasible']} guarded",flush=True)
    return run


def stage_label(floor):
    return "span" if floor is None else f"{100*floor:g}"


def seed_centers(mode, floor, accepted, incoming):
    eligible = [r for r in accepted if floor is None or coverage(r)>=floor]
    incumbent = min(eligible,key=footprint,default=None)
    if incumbent is None:
        incumbent = max(accepted,key=coverage,default=None)
    points = ([{**incumbent["design"],"seed_source":"verified_warm_start"}] if incumbent else [])
    points.extend(incoming)
    points.extend({**p,"seed_source":"saved_4x6_pilot"} for p in mode["seeds"][:6])
    return unique(points)[:8]


def new_round(mode, floor, tag, budget, seed, centers, samples=()):
    _, guarded = layout_configs(6,floor)
    if samples:
        guarded = repair_config(guarded,samples)
    lo, hi = np.asarray(guarded.bounds).T
    draws = qmc.Sobol(len(lo),scramble=True,seed=seed).random_base2(int(np.ceil(np.log2(ATTEMPTS))))
    return {"label":f"{mode['id']}_{stage_label(floor)}_{tag}", "mode":mode["id"],
            "floor":floor, "budget":budget, "seed":seed, "centers":centers,
            "targets":samples,"guarded":guarded,"lo":lo,"hi":hi,"draws":draws,
            "attempts":[],"starts_seen":set(),"runs":[],"screens":[],"finalists":[]}


def used(round_data):
    return sum(r["counts"]["distinct_design_evaluations"] for r in round_data["runs"])


def solve_rounds(rounds, executor):
    while True:
        pending = []
        for r in rounds:
            remaining = r["budget"]-used(r)
            # Batches replenish short solves without exceeding the shared budget.
            for _ in range(3):
                if remaining<=0 or len(r["attempts"])>=r.get("max_attempts", ATTEMPTS):
                    break
                start = next_start(r)
                if start is None:
                    continue
                _, cfg = start
                limit = min(EVALUATIONS_PER_START,remaining)
                objective = r.get("objective", "material_area" if r["floor"] is None else "folded_footprint")
                pending.append((r,executor.submit(solve_job,(r["label"],r["attempts"][-1],cfg,limit,objective))))
                remaining -= limit
        if not pending:
            if any(used(r)<r["budget"] and len(r["attempts"])<r.get("max_attempts", ATTEMPTS) for r in rounds):
                continue
            break
        for r,f in pending:
            r["runs"].append(f.result())


def score_path(p, objective):
    s = p["sample_screen"]
    return (bool(s["failures"]),s["pairs"],s["events"],p[objective],s["inconclusive"])


def screen_rounds(rounds, executor, accepted, checked):
    jobs = []
    for r in rounds:
        objective = "material_area" if r["floor"] is None else "folded_footprint"
        populated = [run["feasible_candidates"] for run in r["runs"] if run["feasible_candidates"]]
        leaders = sorted((ps[0] for ps in populated),key=lambda p:p[objective])
        others = sorted((p for ps in populated for p in ps[1:]),key=lambda p:p[objective])
        candidates = [p for p in unique(leaders+others) if design_key(p) not in checked[r["mode"]]]
        jobs.extend((r,executor.submit(candidate_screen,p)) for p in candidates[:PRESCREEN_LIMIT])
    for r,future in jobs:
        r["screens"].append(future.result())
    verifying = []
    for r in rounds:
        objective = "material_area" if r["floor"] is None else "folded_footprint"
        ranked = sorted(r["screens"],key=lambda p:score_path(p,objective))
        if ranked:
            best = ranked[0]
            independent = [p for p in ranked if p["independent"] and p["start_id"]!=best["start_id"]]
            shortest = min(ranked,key=lambda p:p[objective])
            shortlist = unique([best,*independent[:1],shortest,*ranked])[:FINALISTS]
            for i,p in enumerate(shortlist,1):
                verifying.append((r,executor.submit(verify_job,(f"{r['label']}_{i}",p,r["floor"],r["targets"]))))
    for r,future in verifying:
        v = future.result()
        r["finalists"].append(v)
        checked[r["mode"]].add(design_key(v["design"]))
        if v["verification"]["passed"]:
            accepted[r["mode"]].append(v)
    for r in rounds:
        print(f"{r['label']}: {used(r)}/{r['budget']} geometry evaluations, "
              f"{len(r['finalists'])} full finalist checks",flush=True)


def replay_seeds(records):
    return [{**r["design"],"seed_source":r["label"]} for r in records]


def repair_seeds(rounds):
    # Try an audited engineering-feasible crossing before using points that
    # still have both separation and engineering violations to remove.
    screened = [p for r in rounds for p in r["screens"]]
    screened.sort(key=lambda p:score_path(p,"folded_footprint"))
    misses = [run["closest_infeasible"] for r in rounds for run in r["runs"] if run["closest_infeasible"]]
    misses.sort(key=lambda p:p["max_normalized_violation"])
    return [{**p,"seed_source":"prior_repair_candidate"} for p in unique(screened[:3]+misses[:2])]


def repair_wave(modes, floor, rounds, controls, cap, seed, executor, accepted, checked):
    by_mode = {m["id"]:[r] for m,r in zip(modes,rounds,strict=True)}
    for step in range(REPAIR_ROUNDS):
        jobs = []
        for j, mode in enumerate(modes):
            name = mode["id"]
            history = by_mode[name]
            passed_here = any(r["verification"]["passed"] for q in history for r in q["finalists"])
            if floor is None and passed_here:
                continue
            incumbent = min((footprint(v) for v in accepted[name] if floor is None or coverage(v)>=floor),
                            default=np.inf)
            rejects = [r for q in history for r in q["finalists"] if not r["verification"]["passed"]]
            if floor is not None:
                # A passing witness can coexist with a much smaller candidate
                # whose crossing still blocks footprint improvement.
                rejects = [r for r in rejects if 100*r["design"]["folded_footprint"]<incumbent
                           and verified_crossings(r)]
                rejects.sort(key=lambda r:r["design"]["folded_footprint"])
            archived = [controls["T2"]] if name=="T2" and not np.isfinite(incumbent) else []
            seeds = repair_seeds(history)+replay_seeds(archived)
            faces = build_model(mode["seeds"][0]["x"],config_for(mode["seeds"][0],layout_configs(6)[0])).faces
            old = history[-1]["targets"]
            if archived and not step:
                old = (*old, (CONTROL_ANGLE,*CONTROL_PAIR))
            recurrence = controls["archived_rejections"]["pairs"] if archived else ()
            # Use fresh blockers before archived repeats on the second round.
            source = rejects if step and rejects else archived+rejects
            new = choose_targets([e for r in source for e in verified_crossings(r)],old,faces,recurrence)
            if not new and old==history[-1]["targets"]:
                continue
            centers = seed_centers(mode,floor,accepted[name],seeds)
            budget = cap//REPAIR_ROUNDS + (cap%REPAIR_ROUNDS if step==0 else 0)
            if budget:
                if floor is not None and rejects:
                    # Use the exact compact rejection as a repair start, even
                    # when a warm start would consume most of a small budget.
                    centers = unique(replay_seeds(rejects[:2])+centers)
                data = new_round(mode,floor,f"repair{step+1}",budget,seed+10*(step+1)+j,
                                 centers,(*old,*new))
                history.append(data)
                jobs.append(data)
        solve_rounds(jobs,executor)
        screen_rounds(jobs,executor,accepted,checked)
    return by_mode


def first_block(rounds):
    chronological = [r for q in rounds for r in q["finalists"]]
    if not chronological:
        if any(p["closest_infeasible"] for q in rounds for p in q["runs"]):
            return ("guarded_engineering_or_separation" if any(q["targets"] for q in rounds)
                    else "guarded_engineering"), None
        return "geometry", None
    r = chronological[0]
    v = r["verification"]
    events = verified_crossings(r)
    first = min(events,key=lambda e:e["gamma_radians"],default=None)
    return v["rejection_stage"], first


def serialize(round_data):
    return {**{k:v for k,v in round_data.items() if k not in ("guarded","lo","hi","draws","starts_seen")},
            "actual_evaluations":used(round_data)}


def study(modes, controls, budget, repair_budget, executor):
    names = [m["id"] for m in modes]
    accepted = {name:[] for name in names}
    checked = {name:set() for name in names}
    checked["T2"].add(design_key(controls["T2"]["design"]))
    stopped, cells = set(), []
    for k,floor in enumerate((None,*FLOORS)):
        active, round_data = [], []
        for i,m in enumerate(modes):
            name = m["id"]
            prior = max((coverage(v) for v in accepted[name]),default=0.)
            if name in stopped or (floor not in (None,.45,.50) and prior>=floor):
                cells.append({"mode":name,"floor":floor,"status":
                              "earlier_stage_unresolved" if name in stopped else "covered_by_witness","rounds":[]})
                continue
            active.append(m)
            centers = seed_centers(m,floor,accepted[name],[])
            round_data.append(new_round(m,floor,"ordinary",budget,SEED+100*k+i,centers))
        solve_rounds(round_data,executor)
        screen_rounds(round_data,executor,accepted,checked)
        history = repair_wave(active,floor,round_data,controls,repair_budget,SEED+100*k,
                              executor,accepted,checked)
        for name, rounds in history.items():
            eligible = [a for a in accepted[name] if floor is None or coverage(a)>=floor]
            blocking, event = first_block(rounds) if not eligible else (None,None)
            cells.append({"mode":name,"floor":floor,"status":"verified" if eligible else "unresolved",
                          "first_block":blocking,"first_block_event":event,
                          "rounds":[serialize(r) for r in rounds]})
            if not eligible:
                stopped.add(name)
    challenges = []
    baseline = controls["historical"][1]
    for index,m in enumerate(modes):
        name = m["id"]
        leader = min((r for r in accepted[name] if coverage(r)>=.5),key=footprint,default=None)
        if leader is None or footprint(leader)>footprint(baseline)+CHALLENGE_CM2:
            continue
        historical = {"id":"A","seeds":[{**r["design"]} for r in controls["historical"]]}
        accepted.setdefault("A",list(controls["historical"]))
        checked.setdefault("A",{design_key(r["design"]) for r in controls["historical"]})
        pair = [new_round(mode,.50,"confirm",budget,SEED+700+2*index+i,
                          seed_centers(mode,.50,accepted[mode["id"]],[]))
                for i,mode in enumerate((m,historical))]
        solve_rounds(pair,executor)
        screen_rounds(pair,executor,accepted,checked)
        challenges.extend(serialize(r) for r in pair)
    return {"stages":cells,"verified":accepted,"confirmation":challenges}


def run(args):
    from .rffqm_alternate_outputs import save

    files = ["verification.json.gz","verification.partial.json.gz","per_mode.csv","per_stage.csv","reproduce.txt"]
    protect_inputs(args.output_dir, files, [SOURCE])
    start = time.perf_counter()
    historical, rejects, pilots, provenance = read_archive()
    with ProcessPoolExecutor(args.workers) as executor:
        controls = audit_controls(historical,rejects,executor)
        modes, screened = select_modes(pilots,historical,rejects,executor)
        print("Selected "+", ".join(f"{m['id']} ({len(unique(m['seeds']))} seed shapes)" for m in modes),
              flush=True)
        result = study(modes,controls,args.evaluations,args.repair_evaluations,executor)
    args_text = shlex.join(["--workers",str(args.workers),"--evaluations",str(args.evaluations),
                            "--repair-evaluations",str(args.repair_evaluations),"--output-dir",str(args.output_dir)])
    command = "conda run --no-capture-output -n origami python -m folding_demo.rffqm_alternate_followup "+args_text
    result.update(provenance=provenance,controls=controls,pilot=screened,modes=modes,
                  mode_signatures={m["id"]:mode_key(m["seeds"][0]) for m in modes},command=command,
                  elapsed_seconds=time.perf_counter()-start)
    save(result,args.output_dir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=OUTPUT)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--evaluations",type=int,default=DEFAULT_BUDGET)
    parser.add_argument("--repair-evaluations",type=int,default=DEFAULT_REPAIR)
    args = parser.parse_args()
    if min(args.evaluations,args.workers)<1 or args.repair_evaluations<0:
        parser.error("Use positive worker and ordinary budgets and a nonnegative repair budget")
    run(args)


if __name__=="__main__":
    main()
