"""Matched-start audit of four nested 4×4 fixed-branch crease families."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import time

import numpy as np
import scipy

from folding_demo.adapter import UPSTREAM_COMMIT
from folding_demo.config import (RedistributedLengthMiuraConfig, SplitAngleMiuraConfig,
                     SplitRedistributedMiuraConfig)
from folding_demo.evaluate import evaluate_design, parameters_dict, parameters_vector
from folding_demo.studies.miura.final_baseline_audit import (CAP, FAMILIES, GAMMAS, NEAR_DEGREES, RELATIVE_GUARD,
                                  SEED, SOBOL_COUNT, audit_check, family_config,
                                  paired_starts, rank_candidates)
from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.optimize import optimize_design
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs

OUTPUT = Path("outputs/rffqm_design_space")
SOURCE = Path("outputs/final_baseline_audit/verification.json")
SOURCE_REVISION = "ae1bc8821480da68a80178f126e681bc8fd56a1c"
WINDOW = 5.0
EXTRA_CONFIGS = {"B": SplitAngleMiuraConfig, "C": RedistributedLengthMiuraConfig,
                 "D": SplitRedistributedMiuraConfig}
COMMAND = "conda run --no-capture-output -n origami python -m folding_demo.rffqm_design_space --workers 4"
REPEAT_FOOTPRINT_CM2 = 0.01


def configs(family):
    adjustable = family != "uniform"
    pair = family_config(CAP, WINDOW, 15., "nonuniform" if adjustable else "uniform")
    if family not in EXTRA_CONFIGS:
        return pair
    cls = EXTRA_CONFIGS[family]
    return tuple(cls(**(asdict(c) | {"initial": cls.initial, "bounds": cls.bounds})) for c in pair)


def paired_family_starts(family):
    names = configs(family)[1].variable_names
    splits = np.deg2rad([0., 7.5, -7.5])
    lengths = (0., 0.125, -0.125)
    starts = []
    for i, base in enumerate(paired_starts()):
        controls = {"delta": 0., "s": float(splits[i % 3]), "t": lengths[(i // 3) % 3]}
        starts.append(base + tuple(controls[name] for name in names[3:]))
    return starts


def rebuild_check(x, original):
    saved = parameters_dict(x, original.variable_names)
    rebuilt = parameters_vector(saved, original.variable_names)
    # The target adds measurements only. The original coverage threshold stays unset.
    return audit_check(rebuilt, replace(original, coverage_target=(4., 3.)), WINDOW)


def saved_references():
    raw = (REPOSITORY_ROOT / SOURCE).read_bytes()
    pinned = subprocess.check_output(["git", "show", f"{SOURCE_REVISION}:{SOURCE}"], cwd=REPOSITORY_ROOT)
    if raw != pinned:
        raise ValueError(f"{SOURCE} differs from its pinned audit revision")
    rows = json.loads(raw)["results"]
    references = {}
    for saved_family, family in zip(FAMILIES, ("uniform", "A"), strict=True):
        row, = [r for r in rows
                if r["name"] == "window_tight" and r["family"] == saved_family]
        winner = row["winner"]
        original, _ = configs(family)
        p = winner["verification"]["original_verification"]["original_evaluation"]["parameters"]
        x = parameters_vector(p, original.variable_names)
        check = rebuild_check(x, original)
        fresh = check["original_verification"]["original_evaluation"]
        footprint = fresh["measurements"]["folded"]["projected_rectangle_area"] if fresh["geometry_valid"] else None
        if not check["passed"] or footprint is None or abs(footprint - winner["footprint"]) > 1e-8:
            raise RuntimeError(f"Saved {saved_family} failed reproduction: {footprint=}, "
                               f"{check['rejection_stage']=}, {check['near_closure_status']=}")
        references[family] = {"x": x, "footprint": footprint, "source": f"saved_{saved_family}_audit",
                              "prior_footprint": winner["footprint"], "verification": check}
        print(f"Rebuilt {saved_family} audit reference: {CM**2 * footprint:.8f} cm²", flush=True)
    return references, {"path": str(SOURCE), "revision": SOURCE_REVISION,
                        "sha256": hashlib.sha256(raw).hexdigest()}


def search_family(family):
    _, guarded = configs(family)
    pool, runs, distinct = search_starts(guarded, enumerate(paired_family_starts(family), 1))
    print(f"Family {family}: {len(distinct):,} distinct search keys, {len(pool):,} guarded feasible", flush=True)
    return pool, search_effort(pool, runs, distinct)


def search_starts(guarded, starts, *, evaluation_budget=None):
    pool, runs, distinct = {}, [], set()
    for start_id, x0 in starts:
        result = optimize_design(replace(guarded, initial=x0), evaluation_budget=evaluation_budget)
        feasible = []
        for p in result["evaluation_trace"]:
            if p["parameters"] is None:
                continue
            x = parameters_vector(p["parameters"], guarded.variable_names)
            distinct.add(x)
            if p["numerically_feasible"]:
                origin = {"start_id": start_id, "evaluation_index": p["evaluation_index"]}
                footprint = p["folded_footprint"]
                candidate = pool.setdefault(x, {"x": x, "footprint": footprint, "source": "paired_sobol",
                                                 "sobol_origins": []})
                candidate["sobol_origins"].append(origin)
                feasible.append(footprint)
        solver = result["solver"]
        returned = solver["returned_point"]
        runs.append({"start_id": start_id, "start": parameters_dict(x0, guarded.variable_names),
                     "counts": result["search_evaluation_counts"],
                     "runner_finalization_counts": result["evaluation_counts"],
                     "solver": {k: v for k, v in solver.items() if k != "returned_point"},
                     "returned_parameters": returned["parameters"] if returned else None,
                     "returned_guarded_feasible": result["solver_returned_point_feasible"],
                     "best_guarded_footprint": min(feasible, default=None),
                     "geometry_failures": result["geometry_failures"], "elapsed_seconds": result["elapsed_seconds"]})
    return pool, runs, distinct


def search_effort(pool, runs, distinct):
    return {"starts": runs, "unique_search_keys": len(distinct), "guarded_candidate_count": len(pool),
            "evaluations": sum(r["counts"]["distinct_design_evaluations"] for r in runs),
            "geometry_failures": sum(r["counts"]["geometry_failures"] for r in runs)}


def select_family(family, search, transfers):
    original, guarded = configs(family)
    independent, effort = search
    checks, transfer_records, pool = {}, [], independent.copy()

    def verify(x):
        if x not in checks:
            checks[x] = {"check_id": len(checks) + 1, **rebuild_check(x, original)}
        return checks[x]

    for source, witness in transfers:
        if witness is None:
            continue
        p = witness["verification"]["original_verification"]["original_evaluation"]["parameters"].copy()
        p.setdefault("s_radians", 0.)
        p.setdefault("t", 0.)
        x = parameters_vector(p, original.variable_names)
        check = verify(x)
        # Give an exact duplicate its transfer label while retaining its independent origins.
        record = {"source": source, "x": x, "passed": check["passed"], "check_id": check["check_id"]}
        transfer_records.append(record)
        if check["passed"] and pool.get(x, {}).get("source", "paired_sobol") == "paired_sobol":
            pool[x] = {"source": source, "x": x, "footprint": witness["footprint"],
                       "sobol_origins": independent.get(x, {}).get("sobol_origins", [])}
    winner, ranked = rank_candidates(pool, verify)
    # Also find the best independently screened point if a transfer wins.
    solo, solo_ranked = rank_candidates(independent, verify) if winner and winner["source"] != "paired_sobol" else (winner, ranked)
    repeat_check = None
    if solo:
        source_ids = {origin["start_id"] for origin in solo["sobol_origins"]}
        cutoff = solo["footprint"] + REPEAT_FOOTPRINT_CM2 / CM**2
        repeat = min((p for x, p in independent.items() if x != solo["x"] and p["footprint"] <= cutoff
                      and any(o["start_id"] not in source_ids for o in p["sobol_origins"])),
                     key=lambda p: p["footprint"], default=None)
        if repeat:
            check = verify(repeat["x"])
            repeat_check = {**repeat, "check_id": check["check_id"], "passed": check["passed"],
                            "rejection_stage": check["rejection_stage"]}
    if winner:
        fresh_guarded = evaluate_design(winner["x"], guarded)
        winner.update(verification=verify(winner["x"]), guarded_evaluation=fresh_guarded)
        area = CM**2 * winner["footprint"]
        print(f"Family {family}: {area:.8f} cm² from {winner['source']}; "
              f"{len(ranked)} ranked checks", flush=True)
    else:
        print(f"Family {family}: unresolved after {len(ranked)} ranked checks", flush=True)
    return {"family": family, **effort, "original_config": original.to_dict(), "guarded_config": guarded.to_dict(),
            "transfers": transfer_records, "ranked_checks": ranked, "checks": list(checks.values()),
            "best_independent": solo, "independent_ranked_checks": solo_ranked, "repeat_check": repeat_check,
            "winner": winner}


def replay_without_redistribution(winner):
    """Hold C's original variables fixed and remove t as a separate diagnostic."""
    original, _ = configs("A")
    return rebuild_check(tuple(winner["x"][:4]), original)


def run(output, workers):
    from .rffqm_design_space_outputs import OUTPUT_NAMES, save

    started = time.perf_counter()
    protect_inputs(output, OUTPUT_NAMES, (REPOSITORY_ROOT / SOURCE,))
    references, source = saved_references()
    families = ("A", "B", "C", "D")
    if workers == 1:
        searched = list(map(search_family, families))
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            searched = list(executor.map(search_family, families))
    searches = dict(zip(families, searched, strict=True))
    saved = ("saved_one_adjustment_at_zero", references["A"])
    result_a = select_family("A", searches["A"], [saved])
    from_a = ("verified_A_at_zero", result_a["winner"])
    results = [result_a]
    for family in ("B", "C"):
        results.append(select_family(family, searches[family], [saved, from_a]))
    result_d = select_family("D", searches["D"], [
        saved, from_a, ("verified_B_at_t_zero", results[1]["winner"]),
        ("verified_C_at_s_zero", results[2]["winner"]),
    ])
    c_winner = results[2]["winner"]
    zero_t_replay = replay_without_redistribution(c_winner) if c_winner else None
    report = {"source": source, "references": references, "families": [*results, result_d],
              "zero_redistribution_replay": zero_t_replay,
              "sobol_seed": SEED, "starts_per_family": SOBOL_COUNT, "relative_guard": RELATIVE_GUARD,
              "material_cap_cm2": CAP * CM**2, "coverage_target_cm": [40., 30.],
              "repeatability_window_cm2": REPEAT_FOOTPRINT_CM2, "command": COMMAND,
              "standard_collision_gammas_radians": GAMMAS.tolist(),
              "near_closure_gammas_degrees": NEAR_DEGREES.tolist(),
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "scipy": scipy.__version__, "upstream_commit": UPSTREAM_COMMIT,
                          "workers": workers, "elapsed_seconds": time.perf_counter() - started}}
    save(report, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=4)
    args = parser.parse_args()
    run(args.output_dir, args.workers)


if __name__ == "__main__":
    main()
