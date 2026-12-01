"""Compare two 4×6 folding modes in a fixed box across sampled stowage states."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path
import shlex
import time

import numpy as np
from scipy.stats import qmc

from folding_demo.deployment import check_deployment_window
from folding_demo.evaluate import build_model
from folding_demo.output_paths import protect_inputs
from folding_demo.studies.rffqm_modes.rffqm_alternate_followup import new_round, serialize, solve_rounds, used
from folding_demo.studies.rffqm_modes.rffqm_alternate_repair import choose_targets, verified_crossings
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs
from folding_demo.studies.rffqm_modes.rffqm_mode_coverage import design_key, unique
from folding_demo.rffqm_stowage_box import FixedBoxConfig
from .rffqm_stowage_verify import FLOOR, HEIGHT, INITIAL, SOURCE, check_stowage, controls_and_seeds, read_archive
from folding_demo.studies.miura.final_baseline_audit import RELATIVE_GUARD

OUTPUT = Path("outputs/rffqm_stowage_study")
OUTPUT_NAMES = ("comparison.csv","verification.json.gz","stowage_dimensions.png","reproduce.txt")
SEED = 795681
ATTEMPTS = 96
FINALISTS = 4


def make_round(mode, index, budget, seeds, state, fallback=False):
    angles, deploy, repair = (state[k] for k in ("angles","deploy","repair"))
    r = new_round({"id":mode},FLOOR,f"{'height' if fallback else 'box'}{index+1}",
                  budget,SEED+100*int(fallback)+2*index+(mode=="T2"),seeds)
    _, guarded = layout_configs(6,FLOOR,deploy)
    r["guarded"] = FixedBoxConfig(**asdict(guarded),fixed_box_gammas=angles,
                                 fixed_box_height_limit=None if fallback else HEIGHT*(1-RELATIVE_GUARD),
                                 separation_samples=repair)
    r.update(angles=angles, deployment_angles=r["guarded"].deployment_gammas, targets=repair,
             max_attempts=ATTEMPTS,
             objective="stowage_box_height" if fallback else "stowage_box_footprint")
    r["draws"] = qmc.Sobol(len(seeds[0]["x"]),scramble=True,seed=r["seed"]).random_base2(7)
    return r


def box_value(record, name):
    return record["dense_box"][name]


def choose_starts(mode, prior, accepted, fallback, control):
    key = "height" if fallback else "footprint"
    ordered = sorted(accepted,key=lambda r:box_value(r,key))
    warm = [{**r["design"],"seed_source":r["label"]} for r in ordered[:2]]
    near = []
    for r in reversed(prior):
        points = [p for run in r["runs"] for p in (*run["feasible_candidates"],run["closest_infeasible"]) if p]
        metric = r["objective"]
        ordered_near = sorted(points,key=lambda p:(p["max_normalized_violation"],p[metric]))
        if ordered_near:
            near.append({**ordered_near[0],"seed_source":r["label"]+"_numerical"})
    # Rebuild the endpoint winner, then move among distinct archived shapes.
    saved = {**mode["saved"],"seed_source":control["label"]}
    offset = min(len(prior),len(mode["seeds"])-1)
    bank = mode["seeds"]
    alternate = bank[offset:]+bank[:offset]
    return unique([*warm,*near[:2],saved,*alternate])[:8]


def ranked_candidates(r, already):
    metric = r["objective"]
    feasible = [p for run in r["runs"] for p in run["feasible_candidates"] if design_key(p) not in already]
    near = [run["closest_infeasible"] for run in r["runs"] if run["closest_infeasible"]
            and design_key(run["closest_infeasible"]) not in already]
    ranked = sorted(unique(feasible),key=lambda p:p[metric])
    if not ranked:
        return sorted(unique(near),key=lambda p:p["max_normalized_violation"])[:2]
    best = ranked[0]
    independent = [p for p in ranked if p["independent"] and p["start_id"]!=best["start_id"]]
    starts = {}
    for p in ranked:
        starts.setdefault(p["start_id"],p)
    return unique([best,*independent[:1],*starts.values(),*ranked])[:FINALISTS]


def verify_rounds(rounds, executor, verified, checked, fallback=False):
    pending = []
    for r in rounds:
        name = r["mode"]
        existing = checked[name]
        candidates = ranked_candidates(r,existing)
        jobs = [(f"{r['label']}_candidate{i}",p,r["angles"],None if fallback else HEIGHT,r["targets"],False)
                for i,p in enumerate(candidates,1)]
        pending.extend((r,executor.submit(check_stowage,job)) for job in jobs)
    for r,f in pending:
        record = f.result()
        r["finalists"].append(record)
        name = r["mode"]
        checked[name].add(design_key(record["design"]))
        if record["passed"]:
            verified[name].append(record)
    for r in rounds:
        print(f"{r['label']}: {used(r)}/{r['budget']} evaluations, {len(r['finalists'])} verified or rejected finalists",
              flush=True)


def refine(state, finalists, model, incumbent, *, fallback):
    angles, deploy, repair = (state[k] for k in ("angles","deploy","repair"))
    additions = {p["gamma_radians"] for r in finalists for p in r["new_extrema"].values()}
    extra_deploy, crossings = set(), []
    for candidate in finalists:
        v = candidate["verification"]
        if v is None or v["passed"]:
            continue
        dense = v["dense_deployment"]
        if dense and dense["worst_violation"]:
            extra_deploy.add(dense["worst_violation"]["activation_gamma_radians"])
        if candidate["dense_box"]:
            key = "height" if fallback else "footprint"
            if incumbent is None or box_value(candidate,key)<box_value(incumbent,key):
                crossings.extend(verified_crossings(candidate))
    repair = (*repair,*choose_targets(crossings,repair,model.faces,limit=8))
    current_deploy = deploy or layout_configs(6,FLOOR)[1].deployment_gammas
    return {"angles":tuple(sorted(set(angles)|additions)),
            "deploy":tuple(sorted(set(current_deploy)|extra_deploy)), "repair":repair}


def phase_budgets(budget, fallback):
    # Splitting the allowance reserves genuine search effort for missed extrema
    # and collision repair. With no flags the remainder buys independent starts.
    first = budget//2
    if fallback:
        return first, budget-first
    second = (budget-first)//2
    return first, second, budget-first-second


def run_phase(names, modes, controls, verified, states, history, checked, budget, executor, *, fallback=False):
    results = {name:[] for name in names}
    counts = {name:0 for name in names}
    allowance = 0
    for index, limit in enumerate(phase_budgets(budget,fallback)):
        allowance += limit
        rounds = []
        for name in names:
            # Reassign unused calls after any early-stop attempt cap.
            remaining = allowance-counts[name]
            if remaining <= 0:
                continue
            prior = [*history[name],*results[name]]
            centers = choose_starts(modes[name],prior,verified[name],fallback,controls[name])
            rounds.append(make_round(name,index,remaining,centers,states[name],fallback))
        solve_rounds(rounds,executor)
        verify_rounds(rounds,executor,verified,checked,fallback)
        for r in rounds:
            name = r["mode"]
            results[name].append(r)
            counts[name] += used(r)
            mode = modes[name]["saved"]
            model = build_model(mode["x"],config_for(mode,layout_configs(6,FLOOR)[0]))
            key = "height" if fallback else "footprint"
            incumbent = min(verified[name],key=lambda v:box_value(v,key),default=None)
            observations = list(r["finalists"])
            if not index and not fallback:
                observations.append(controls[name])
            states[name] = refine(states[name],observations,model,incumbent,fallback=fallback)
    return results


def unique_records(records):
    return list({design_key(r["design"]):r for r in reversed(records)}.values())


def scale_span_only_rejection(record):
    """Check a deterministic span correction while preserving the fold shape."""
    verification = record["verification"]
    if record["blocking_check"] not in ("original_geometry_or_constraints","dense_deployment"):
        return None
    evaluation = verification["evaluation"]
    if not evaluation["geometry_valid"]:
        return None
    constraints = evaluation["normalized_constraints"] | evaluation["normalized_bound_margins"]
    violations = [name for name,margin in constraints.items() if margin < -1e-6]
    if not violations or any(not name.endswith(("_width","_length")) for name in violations):
        return None
    p = record["design"]
    original, guarded = layout_configs(6,FLOOR)
    dense = check_deployment_window(p["x"],config_for(p,original),5.)
    if dense["geometry_failures"] or dense["worst_width"] is None:
        return None
    factor = max(guarded.min_width/dense["worst_width"]["value"],
                 guarded.min_length/dense["worst_length"]["value"])
    if not 1 < factor < 1.001:
        return None
    x = np.asarray(p["x"]).copy()
    x[:original.panel_rows+original.panel_columns] *= factor
    modes = {k:p[k] for k in ("boundary_signs","interior_signs","rotation_signs")}
    return {**modes,"x":tuple(map(float,x)),"independent":p.get("independent",False),
            "start_kind":"deterministic_span_scaling","scale_factor":factor,"scaled_source":record["label"]}


def replay_height_rejections(report, executor):
    """Check promising capped rejections with the cap lifted, outside search."""
    replays = {}
    for name, witnesses in report["fallback_verified"].items():
        known = {design_key(r["design"]) for r in witnesses}
        best_height = min((box_value(r,"height") for r in witnesses),default=np.inf)
        candidates = [r for q in report["rounds"][name] for r in q["finalists"]
                      if r["blocking_check"]=="fixed_box_height"
                      and r["dense_box"] and box_value(r,"height")<best_height
                      and design_key(r["design"]) not in known]
        state = report["last_solve_settings"][name]
        jobs = [(r["label"]+"_height_replay",r["design"],tuple(state["angles"]),None,
                 state["repair"],False) for r in sorted(candidates,key=lambda r:box_value(r,"height"))]
        records = list(executor.map(check_stowage,jobs))
        scaled_jobs = [(r["label"]+"_scaled",p,tuple(state["angles"]),None,state["repair"],False)
                       for r in records if (p:=scale_span_only_rejection(r)) is not None]
        records.extend(executor.map(check_stowage,scaled_jobs))
        replays[name] = records
        witnesses.extend(r for r in records if r["passed"])
        report["verified"][name] = unique_records(
            report["verified"][name]+[r for r in records if r["passed"] and box_value(r,"height")<=HEIGHT])
        report["fallback_verified"][name] = unique_records(witnesses)
    report["height_rejection_replays"] = replays


def study(controls,modes,budget,fallback_budget,executor):
    verified = {name:[] for name in modes}
    states = {name:{"angles":INITIAL,"deploy":None,"repair":()} for name in modes}
    checked = {name:{design_key(controls[name]["design"])} for name in modes}
    for name in modes:
        fitting = [p for p in modes[name]["seeds"] if p["seed_box"]["height"]<=HEIGHT]
        jobs = [(f"{name}_archived_fit_{i}",p,INITIAL,HEIGHT,(),False) for i,p in enumerate(fitting,1)]
        for r in executor.map(check_stowage,jobs):
            checked[name].add(design_key(r["design"]))
            if r["passed"]:
                verified[name].append(r)
    empty = {name:[] for name in modes}
    main = run_phase(list(modes),modes,controls,verified,states,empty,checked,budget,executor)
    unresolved = [name for name in modes if not verified[name]]
    fallback = {name:[] for name in unresolved}
    low = {name:[] for name in unresolved}
    fallback_control = {}
    if unresolved:
        jobs = [(f"{name}_fallback_seed",modes[name]["seeds"][0],states[name]["angles"],None,(),False) for name in unresolved]
        for name,r in zip(unresolved,executor.map(check_stowage,jobs),strict=True):
            fallback_control[name] = r
            if r["passed"]:
                low[name].append(r)
        fallback_checked = {name:{design_key(r["design"]) for r in low[name]} for name in unresolved}
        if fallback_budget:
            fallback = run_phase(unresolved,modes,controls,low,states,main,fallback_checked,
                                 fallback_budget,executor,fallback=True)
        for name in unresolved:
            verified[name].extend(r for r in low[name] if box_value(r,"height")<=HEIGHT)
    return {"rounds":{m:[serialize(r) for r in rounds] for m,rounds in main.items()},
            "fallback_rounds":{m:[serialize(r) for r in rounds] for m,rounds in fallback.items()},
            "fallback_seed_replays":fallback_control,"last_solve_settings":states,
            "verified":{m:unique_records(r) for m,r in verified.items()},
            "fallback_verified":{m:unique_records(r) for m,r in low.items()}}


def run(args):
    from .rffqm_stowage_outputs import save

    protect_inputs(args.output_dir,(*OUTPUT_NAMES,"verification.partial.json.gz"),[SOURCE])
    started = time.perf_counter()
    archive,source = read_archive()
    with ProcessPoolExecutor(args.workers) as executor:
        controls,modes = controls_and_seeds(archive,executor)
        report = study(controls,modes,args.evaluations,args.fallback_evaluations,executor)
        replay_height_rejections(report,executor)
    command = ("conda run --no-capture-output -n origami python -m folding_demo.rffqm_stowage_study "+
               shlex.join(["--workers",str(args.workers),"--evaluations",str(args.evaluations),
                           "--fallback-evaluations",str(args.fallback_evaluations),"--output-dir",str(args.output_dir)]))
    report.update(controls=controls,seed_witnesses=modes,provenance=source,command=command,
                  elapsed_seconds=time.perf_counter()-started)
    save(report,args.output_dir)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=OUTPUT)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--evaluations",type=int,default=7200)
    parser.add_argument("--fallback-evaluations",type=int,default=4800)
    args=parser.parse_args()
    if min(args.evaluations,args.workers)<1 or args.fallback_evaluations<0:
        parser.error("Use positive worker and matched budget counts and a nonnegative fallback budget")
    run(args)


if __name__=="__main__":
    main()
