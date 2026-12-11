"""Bounded strict-feasibility repairs and a fixed-parameter one-angle ablation.

Run in the pinned environment, into a new directory:
python -m folding_demo.studies.miura.final_numerical_review --workers 4 --output-dir NEW
Historical archives are read-only. The separate consolidated replay is run by its
existing CLI; this study does not repeat optimization or a folding-mode search.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import platform
import subprocess
import time

import mpmath as mp
import numpy as np
import scipy
from scipy.optimize import minimize

from folding_demo.collisions import COLLISION_TYPES
from folding_demo.checks import CHECK_ANGLES
from folding_demo.deployment import check_deployment_window
from folding_demo.evaluate import build_model, evaluate_design, model_from_parameters
from folding_demo.geometry import TOLERANCE
from folding_demo.optimize import EvaluationCache, EvaluationLimit, FAILURE_CONSTRAINT
from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.rffqm_precise_contacts import ALLOWED, compare_pair
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh
from folding_demo.rffqm_refined_verification import precise_models, verify_refined
from folding_demo.screen_collisions import GAMMAS, RECHECK_OFFSET, screen_model
from folding_demo.studies.miura.final_baseline_audit import NEAR_GAMMAS
from folding_demo.studies.consolidation.registry import REGISTRY, load_registry, resolve


REPAIR_GUARD = 2e-8
REPAIR_RADIUS = 2e-5  # fraction of each original parameter interval
REPAIR_BUDGET = 250
REVIEW_DEGREES = (179.889, 179.917735, 179.954)


def save(path, data):
    with gzip.open(path, "wt", encoding="utf-8") as stream:
        json.dump(data, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")


def strict_constraints(evaluation, dense=None):
    """Require raw signed margins >=0; do not use the historical tolerance."""
    if not evaluation["geometry_valid"]:
        return False
    passed = min(evaluation["constraint_margins"].values()) >= 0
    passed &= min(evaluation["normalized_bound_margins"].values()) >= 0
    return bool(passed and (dense is None or dense["passed"]))


def geometric_repair(x, config):
    """A small feasible starting point for minimum-displacement SLSQP."""
    candidate = np.array(x, dtype=float)
    e = evaluate_design(candidate, config)
    features = e["measurements"]["flat_mesh_features"]
    excess = features["maximum_acute_corner_angle_degrees"] - np.rad2deg(config.max_corner_angle)
    if excess >= 0 and "alpha" in config.variable_names:
        candidate[config.variable_names.index("alpha")] -= np.deg2rad(excess+1e-5)
        e = evaluate_design(candidate, config)
    edge = e["measurements"]["flat_mesh_features"]["minimum_edge_length"]
    factor = max(1., (config.min_panel_edge+5e-8)/edge)
    for i, name in enumerate(config.variable_names):
        if name in ("a", "b") or name.startswith(("left_", "bottom_")) and "offset" not in name:
            candidate[i] *= factor
    return candidate


def repair(x, original):
    """Try the requested delta change, then bounded minimum-displacement SQP.

    This is a feasibility repair, not a fresh minimum-footprint search. Keep the
    solver return, all actual evaluations and the selected feasible point apart.
    """
    config = replace(original, coverage_target=None) if original.min_coverage is None else original
    x = np.array(x, dtype=float)
    before = evaluate_design(x, config)
    result = dict(original_x=x.tolist(), original_evaluation=before, selected_x=None,
                  method=None, solver=None, actual_evaluations=[], callback_history=[])
    if strict_constraints(before):
        return {**result, "selected_x": x.tolist(), "method": "already strictly feasible"}
    if config.variable_names == ("a", "b", "alpha", "delta"):
        candidate = x.copy()
        candidate[-1] -= np.deg2rad(.0001)
        evaluation = evaluate_design(candidate, config)
        result["directional_probe"] = dict(x=candidate.tolist(), evaluation=evaluation)
        if strict_constraints(evaluation):
            return {**result, "selected_x": candidate.tolist(), "method": "delta minus 0.0001 degrees"}
    spans = np.diff(np.array(config.bounds), axis=1).ravel()
    radius = REPAIR_RADIUS*spans
    seed = geometric_repair(x, config)
    low, high = np.array(config.bounds).T
    ybounds = list(zip(np.maximum(-1., (low-x)/radius), np.minimum(1., (high-x)/radius)))
    start = np.clip((seed-x)/radius, *np.array(ybounds).T)
    cache = EvaluationCache(config, limit=REPAIR_BUDGET)
    initial = cache(x)
    count = len(initial["normalized_constraints"])+len(initial["normalized_bound_margins"])

    def point(y):
        return x+radius*np.array(y)

    def constraints(y):
        e = cache(point(y))
        if not e["geometry_valid"]:
            return np.full(count, FAILURE_CONSTRAINT)
        return np.array([*e["normalized_constraints"].values(),
                         *e["normalized_bound_margins"].values()])-REPAIR_GUARD

    def callback(y):
        e = cache(point(y))
        result["callback_history"].append(dict(x=point(y).tolist(),
                                                  displacement_objective=float(np.dot(y,y)/2),
                                                  strict_on_solve_grid=strict_constraints(e)))

    try:
        solved = minimize(lambda y: float(np.dot(y,y)/2), start, method="SLSQP", bounds=ybounds,
                          constraints={"type": "ineq", "fun": constraints}, callback=callback,
                          options=dict(maxiter=40, ftol=1e-12, eps=5e-4))
        returned = evaluate_design(point(solved.x), config)
        result["solver"] = dict(success=bool(solved.success), message=str(solved.message),
                                 iterations=int(solved.nit), x=point(solved.x).tolist(),
                                 objective=float(solved.fun), returned_evaluation=returned)
    except EvaluationLimit:
        result["solver"] = dict(success=False, message="Repair evaluation budget exhausted")
    result["actual_evaluations"] = [dict(x=list(key), evaluation=e) for key,e in cache.cache.items()]
    result["evaluation_counts"] = cache.counts()
    result["guard"] = REPAIR_GUARD
    result["parameter_radius"] = radius.tolist()
    pool = [(key,e) for key,e in cache.cache.items() if strict_constraints(e)
            and min(*e["normalized_constraints"].values(), *e["normalized_bound_margins"].values()) >= .8*REPAIR_GUARD]
    if pool:
        selected,_ = min(pool, key=lambda item: float(np.linalg.norm((np.array(item[0])-x)/radius)))
        result.update(selected_x=list(selected), method="bounded minimum-displacement SLSQP archive")
    elif strict_constraints(evaluate_design(seed, config)) and np.max(abs((seed-x)/radius)) <= 1:
        result.update(selected_x=seed.tolist(), method="bounded geometric scaling/angle repair")
    return result


def extrema(vertices):
    scale = max(1., float(np.ptp(vertices, axis=0).max()))
    result = {}
    for axis, name in enumerate(("x", "y")):
        for label, operation in (("min", np.min), ("max", np.max)):
            value = float(operation(vertices[:,axis]))
            result[f"{name}_{label}"] = dict(value=value,
                supporting_vertex_ids=np.flatnonzero(abs(vertices[:,axis]-value) <= TOLERANCE*scale).tolist())
    return result


def measure(job):
    name, x, config = job
    config = replace(config, coverage_target=(4.,3.))
    model = build_model(x, config)
    evaluation = evaluate_design(x, config, model=model)
    if not evaluation["geometry_valid"]:
        return dict(name=name, x=list(x), row=dict(name=name, geometry_valid=False,
                                                  delta_degrees=float(np.rad2deg(x[-1]))), evaluation=evaluation)
    dense = check_deployment_window(x, config, 5., model=model)
    m = evaluation["measurements"]
    f, features = m["folded"], m["flat_mesh_features"]
    raw = evaluation["constraint_margins"]
    row = dict(name=name, a=float(x[0]), b=float(x[1]), alpha_radians=float(x[2]),
               delta_radians=float(x[3]), delta_degrees=float(np.rad2deg(x[3])),
               folded_area_cm2=100*f["projected_rectangle_area"], folded_x_cm=10*f["projected_width"],
               folded_y_cm=10*f["projected_length"], sheet_cm2=100*m["material_area"],
               min_deployed_x_cm=dense["worst_width"]["centimeters"],
               min_deployed_y_cm=dense["worst_length"]["centimeters"],
               min_coverage_percent=100*dense["worst_coverage"]["value"],
               min_edge_cm=10*features["minimum_edge_length"], max_edge_cm=10*features["maximum_edge_length"],
               min_acute_corner_degrees=features["minimum_acute_corner_angle_degrees"],
               max_acute_corner_degrees=features["maximum_acute_corner_angle_degrees"],
               x_margin_cm=10*dense["worst_width"]["signed_margin"],
               y_margin_cm=10*dense["worst_length"]["signed_margin"],
               material_margin_cm2=100*raw["material_area"],
               edge_lower_margin_cm=10*(features["minimum_edge_length"]-config.min_panel_edge),
               edge_upper_margin_cm=10*(config.max_panel_edge-features["maximum_edge_length"]),
               corner_lower_margin_degrees=features["minimum_acute_corner_angle_degrees"]-np.rad2deg(config.min_corner_angle),
               corner_upper_margin_degrees=np.rad2deg(config.max_corner_angle)-features["maximum_acute_corner_angle_degrees"],
               geometry_valid=bool(not dense["geometry_failures"]),
               raw_physical_margins_nonnegative=strict_constraints(evaluation,dense),
               collision_verified=False,
               predicted_x_cm=10*(x[1]+4*x[0]*np.cos(x[2])),
               predicted_y_cm=10*x[0]*np.sin(x[2]))
    folded = model.fold(np.pi)
    return dict(name=name, x=list(map(float,x)), row=row, evaluation=evaluation, dense_deployment=dense,
                folded_vertices=folded.tolist(), flat_vertices=model.flat_vertices.tolist(),
                folded_extrema=extrema(folded), faces=model.faces.tolist())


def verify_job(job):
    name, x, config = job
    started = time.perf_counter()
    verified = verify_refined(x, config, force_precision=True)
    dense = verified["dense_deployment"]
    # Strict status is measured on the original float64 path as well as the
    # independent path. Historical tolerance-based acceptance remains separate.
    original = verified["legacy"]["original_verification"]["original_evaluation"]
    original_dense = check_deployment_window(x, config, 5.)
    strict = strict_constraints(original, original_dense)
    strict_independent = strict_constraints(verified["evaluation"], dense)
    print(f"{name}: verified={verified['passed']}; strict={strict and strict_independent}; {time.perf_counter()-started:.1f}s",flush=True)
    return dict(name=name, x=list(x), verification=verified, raw_dense_deployment=original_dense,
                strict_raw=strict, strict_independent=strict_independent,
                strictly_accepted=bool(verified["passed"] and strict and strict_independent))


def precise_endpoint(x, config):
    model = build_model(x,config)
    records=[]
    for digits in PRECISIONS:
        mesh = PreciseMesh(x,model,digits,variable_names=config.variable_names)
        with mp.workdps(digits):
            v,gap = mesh.fold(np.pi)
            bounds = [(min(p[k] for p in v), max(p[k] for p in v)) for k in (0,1)]
            width, length = [high-low for low,high in bounds]
            records.append(dict(digits=digits, x_cm=mp.nstr(10*width,digits),y_cm=mp.nstr(10*length,digits),
                                area_cm2=mp.nstr(100*width*length,digits), closure_error=gap))
    return dict(x=list(x), endpoints=records)


def external_probe(x, config):
    """Investigate reported states without assuming their ambiguity reproduces."""
    model = build_model(x,config)
    meshes = [PreciseMesh(x,model,n,variable_names=config.variable_names) for n in PRECISIONS]
    cache,rows={},[]
    for degrees in REVIEW_DEGREES:
        gamma=float(np.deg2rad(degrees))
        raw=screen_model(model,angles=(gamma,))
        primary=[]
        for i,j in combinations(range(len(model.faces)),2):
            primary.append(compare_pair(meshes,gamma,i,j,cache))
        shared = [r for r in primary if r["classification"] == "allowed_shared_edge"]
        # Test the two historically ambiguous shared creases at each external
        # state and both in-range offsets, using the existing predicate.
        nearby=[compare_pair(meshes,g,i,j,cache) for i,j in ((8,12),(9,13))
                for g in (gamma-RECHECK_OFFSET,gamma+RECHECK_OFFSET) if 0 <= g <= np.pi]
        rows.append(dict(degrees=degrees,raw=raw,independent_all_pairs=primary,
                         independent_shared_edges=len(shared),nearby_shared_creases=nearby,
                         all_independent_allowed=all(r["classification"] in ALLOWED for r in primary+nearby)))
    return dict(reported_ambiguous_checks=6, observed_ambiguous_checks=sum(len(r["raw"]["flagged_events"]) for r in rows),
                states=rows, platform_specific_observation=True)


def negative_controls():
    """Recheck real rejected designs using the existing contact implementation."""
    from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import SOURCE
    from folding_demo.studies.rffqm_modes.rffqm_alternate_inputs import read_archive, pair_control
    saved=json.loads(SOURCE.read_text())
    search=next(r for r in saved["searches"] if r["family"]=="B7")
    check=next(r for r in search["checks"] if r["check_id"]==1)
    model=model_from_parameters(check["original_verification"]["original_evaluation"]["parameters"])
    b7=compare_pair(precise_models(check["x"],model),float(np.deg2rad(38.5)),8,10,{})
    _,rejects,_,source=read_archive()
    t2=pair_control(rejects[0])
    return dict(B7=b7,T2=t2,T2_source=source,B7_source=dict(path=str(SOURCE),
                sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),family="B7",check_id=1))


def run(output, workers):
    if output.exists():
        raise ValueError("Use a new, nonexistent output directory")
    output.mkdir(parents=True)
    started=time.perf_counter()
    entries=load_registry()["designs"][:4]
    designs={entry["id"]:resolve(entry) for entry in entries}
    report=dict(starting_commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
                working_tree=subprocess.check_output(["git","status","--porcelain=v1"],text=True),
                runtime=dict(python=platform.python_version(),platform=platform.platform(),machine=platform.machine(),
                             numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),
                registry=json.loads(REGISTRY.read_text()), historical_cache_reuse=False,
                budget=dict(repair_evaluations_per_design=REPAIR_BUDGET,repair_radius_fraction=REPAIR_RADIUS,
                            repair_normalized_guard=REPAIR_GUARD), repairs={}, verification={})
    report["inputs"]={name:dict(x=d["x"],original_config=asdict(d["original"]),
                                solve_config=asdict(d["guarded"]),variable_names=d["original"].variable_names)
                      for name,d in designs.items()}
    report["protocol"]=dict(geometry_gammas=CHECK_ANGLES.tolist(),standard_gammas=GAMMAS.tolist(),
                             near_closure_gammas=NEAR_GAMMAS.tolist(),precision_digits=PRECISIONS,
                             nearby_offset_radians=RECHECK_OFFSET,geometry_tolerance=TOLERANCE)
    jobs=[]
    for name,d in designs.items():
        report["repairs"][name]=repair(d["x"],d["original"])
        jobs.append((name,d["x"],d["original"]))
        repaired=report["repairs"][name]["selected_x"]
        if repaired is not None and tuple(repaired) != d["x"]:
            jobs.append((name+"_strict_repair",repaired,d["original"]))
        print(name,"repair:",report["repairs"][name]["method"],flush=True)
    save(output/"repair_search.json.gz",report)
    with ProcessPoolExecutor(workers) as executor:
        for verified in executor.map(verify_job,jobs):
            report["verification"][verified["name"]]=verified
            save(output/"verification_checkpoint.json.gz",report)
        name=entries[1]["id"]
        base=designs[name]
        x=np.array(base["x"])
        fixed=report["repairs"][name]["selected_x"]
        radians={*map(float,np.deg2rad(np.arange(0.,12.50001,.1))),float(x[-1])}
        if fixed is not None:
            radians.add(float(fixed[-1]))
        sweep_jobs=[("fixed_winner",(*x[:-1],delta),base["original"]) for delta in sorted(radians)]
        nearby=[]
        for index,change,label in ((0,.005,"a_plus_0.005"),(1,.005,"b_plus_0.005"),
                                   (2,-np.deg2rad(.25),"alpha_minus_0.25deg")):
            point=x.copy(); point[index]+=change
            for degrees in (0.,5.,10.,11.,float(np.rad2deg(x[-1])),12.5):
                nearby.append((label,(*point[:-1],float(np.deg2rad(degrees))),base["original"]))
        report["sweep"]=list(executor.map(measure,sweep_jobs+nearby))
    accepted={tuple(v["x"]) for v in report["verification"].values() if v["verification"]["passed"]}
    for point in report["sweep"]:
        point["row"]["collision_verified"]=tuple(point["x"]) in accepted
    report["precise_endpoints"]=[precise_endpoint(j[1],base["original"]) for j in sweep_jobs
                                 if j[1][-1] in {*map(float,np.deg2rad((0.,5.,10.,11.))),float(x[-1]),
                                                 *((float(fixed[-1]),) if fixed is not None else ())}]
    report["external_review_probe"]=external_probe(base["x"],base["original"])
    report["negative_controls"]=negative_controls()
    report["implementation_sha256"]={str(p.relative_to(REPOSITORY_ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                                     for p in (REPOSITORY_ROOT/"folding_demo").rglob("*.py")}
    report["elapsed_seconds"]=time.perf_counter()-started
    save(output/"review.json.gz",report)
    from .final_numerical_outputs import export
    export(report,output)
    print(f"Review saved to {output}; {report['elapsed_seconds']:.1f}s",flush=True)
    if not all(r["verification"]["passed"] for r in report["verification"].values()):
        raise RuntimeError("A verification failed; preserved results require investigation")
    if not all(p["all_independent_allowed"] for p in report["external_review_probe"]["states"]):
        raise RuntimeError("An additional independent review-state contact remains unresolved")
    negative=report["negative_controls"]
    if negative["B7"]["classification"] not in COLLISION_TYPES or negative["T2"]["independent"]["classification"] not in COLLISION_TYPES:
        raise RuntimeError("A known rejected crossing did not remain a rejection")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    if args.workers < 1:
        parser.error("Use at least one worker")
    run(args.output_dir,args.workers)


if __name__=="__main__":
    main()
