"""Compare panel layouts at a shared coverage target and folded-package limit."""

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

from .compactness_coverage_study import design_candidate, rank_candidates
from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.coverage_epigraph import solve_coverage
from .deployed_coverage_study import TARGET, WIDTH_CM, missed_activation
from folding_demo.deployment import activation_grid
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.layout_search import promising_starts, reference_shapes, size_shape
from .layout_sweep import FAMILIES, CaseSearch
from .width_material_study import HALF_WIDTH

LAYOUTS = ((4, 4), (4, 6), (6, 4))
CAPS = (1075., 1085., 1100.)
COVERAGE = .38
PACKAGE_CAP = 120.
MIN_AREA = "minimize_footprint_at_38_percent"
MAX_COVERAGE = "maximize_coverage_under_120_cm2"
TASKS = (MIN_AREA, MAX_COVERAGE)
SOBOL_COUNT = 1024
START_LIMIT = 12
LOCAL_LIMIT = 2400
MAX_CAP_REFINEMENTS = 3
SEEDS = (63041, 63042, 63043, 63044, 63045, 63046)
PILOTS = {
    (4, 4): ((.5232426075071953, 1.2901671300614037, 1.2257583527605689, .1705060488348951), (98.39, 38.00)),
    (4, 6): ((.5357618535303256, .8479272360260773, 1.1657209182498829, .23054348334536268), (83.34, 38.62)),
}
SOURCE_COMMIT = "22a78b5f03c877a5a42a361d33e2c65dff67c3d8"
OUTPUT_DIR = "outputs/layout_coverage_study"


def case_search(layout, family, cap, task=None, angles=None):
    search = CaseSearch(layout, WIDTH_CM, HALF_WIDTH, family, ())
    minimum = COVERAGE if task == MIN_AREA else None
    footprint = PACKAGE_CAP / 100 if task == MAX_COVERAGE else None
    common = {"coverage_target": TARGET}
    if angles is not None:
        common["deployment_gammas"] = angles
    search.config = replace(search.config, **common, max_material_area=cap / 100,
                            min_coverage=minimum, max_folded_footprint=footprint)
    search.guarded = replace(search.guarded, **common, max_material_area=cap / 100 * (1 - RELATIVE_GUARD),
                             min_coverage=minimum * (1 + RELATIVE_GUARD) if minimum is not None else None,
                             max_folded_footprint=footprint * (1 - RELATIVE_GUARD) if footprint is not None else None)
    return search


def load_starts():
    """Read only committed inputs and retain starts from the matching mesh."""
    hashes = {}

    def read(path):
        raw = (REPOSITORY_ROOT / path).read_bytes()
        if raw != subprocess.check_output(["git", "show", f"{SOURCE_COMMIT}:{path}"], cwd=REPOSITORY_ROOT):
            raise ValueError(f"{path} differs from the committed study")
        hashes[path] = hashlib.sha256(raw).hexdigest()
        return raw

    def table(path):
        return list(csv.DictReader(io.StringIO(read(path).decode())))

    def same_layout(row, layout, family):
        return (int(row["panel_rows"]), int(row["panel_columns"])) == layout and row["family"] == family

    def coordinates(row, prefix=""):
        x = (float(row[prefix + "a_cm"]) / 10, float(row[prefix + "b_cm"]) / 10,
             float(np.deg2rad(float(row[prefix + "alpha_degrees"]))))
        return x if row["family"] == "uniform" else (*x, float(np.deg2rad(float(row[prefix + "delta_degrees"]))))

    sweep = table("outputs/layout_sweep/summary.csv")
    verification = table("outputs/layout_verification/summary.csv")
    compactness = json.loads(read("outputs/compactness_coverage_study/report.json"))
    starts = {}
    for layout in LAYOUTS:
        for family in FAMILIES:
            rows = [r for r in sweep if same_layout(r, layout, family) and r["status"] == "verified design found"]
            candidates = []
            for window in (0., HALF_WIDTH):
                closest = min((r for r in rows if float(r["activation_half_width_degrees"]) == window),
                              key=lambda r: abs(float(r["minimum_width_cm"]) - WIDTH_CM), default=None)
                if closest:
                    candidates.append({"x": coordinates(closest), "source": "layout_sweep",
                                       "source_width_cm": float(closest["minimum_width_cm"]), "source_half_window_degrees": window})
            if layout == (4, 6):
                for r in verification:
                    width = float(r["minimum_width_cm"])
                    if same_layout(r, layout, family) and r["diagnostic_status"] == "verified design found" and width in (42.5, 45.):
                        candidates.append({"x": coordinates(r, "diagnostic_"), "source": "layout_verification",
                                           "source_width_cm": width})
            if layout == (4, 4):
                for c in compactness["cells"]:
                    if c["family"] == family and c["cap_cm2"] in (120., None) and c["winner"]:
                        candidates.append({"x": parameters_vector(c["winner"]["parameters"]),
                                           "source": "compactness_coverage", "source_footprint_cap_cm2": c["cap_cm2"]})
            starts[layout, family] = candidates
    return starts, {"commit": SOURCE_COMMIT, "sha256": hashes}


def verify_pilot(layout, x, expected):
    search = case_search(layout, "nonuniform", CAPS[-1], MIN_AREA)
    check = search.verify(x)
    w = search.winner(check, {"type": "pilot"}, 1) if check["passed"] else None
    dense = check["dense_deployment"]
    return {"layout": layout, "sheet_cap_cm2": CAPS[-1], "parameters": x,
            "expected_footprint_cm2": expected[0], "expected_coverage_percent": expected[1],
            "measured_footprint_cm2": 100 * w["folded_footprint"] if w else None,
            "measured_coverage_percent": 100 * dense["worst_coverage"]["value"] if dense and dense["worst_coverage"] else None,
            "winner": w, "verification": check}


def sample_layout(layout, family, seed):
    cfg = case_search(layout, family, CAPS[-1]).guarded
    shapes, failures = reference_shapes(replace(cfg, coverage_target=None, enforce_panel_limits=False), SOBOL_COUNT, seed)
    sampled = []
    for shape in shapes:
        x = size_shape(shape, cfg, HALF_WIDTH)["x"]
        e = evaluate_design(x, cfg)
        if not e["geometry_valid"]:
            failures.append({"sample": shape.sample, "phase": "sized", "reason": e["failure_reason"]})
            continue
        margins = e["normalized_constraints"]
        v = max(0., -min(v for k, v in {**margins, **e["normalized_bound_margins"]}.items() if k != "material_area"))
        sampled.append({**design_candidate(x, e, {"type": "sobol", "sample": shape.sample}),
                        "sample": shape.sample, "base_violation": v,
                        "material_area": e["measurements"]["material_area"]})
    return sampled, {"layout": layout, "family": family, "seed": seed, "sobol_draws": SOBOL_COUNT,
                     "sized_geometry_evaluations": len(shapes), "valid_sized_designs": len(sampled),
                     "geometry_failures": failures}


def ranked_samples(samples, config, task):
    ranked = []
    for p in samples:
        violation = max(p["base_violation"], p["material_area"] / config.max_material_area - 1)
        if task == MAX_COVERAGE:
            violation = max(violation, p["search_footprint"] / config.max_folded_footprint - 1)
        else:
            violation = max(violation, 1 - p["search_t"] / config.min_coverage)
        ranked.append({**p, "max_normalized_violation": violation, "negative_coverage": -p["search_t"],
                       "numerically_feasible": violation <= config.feasibility_tolerance})
    return ranked


def run_round(layout, family, cap, task, samples, transfers, angles=None):
    search = case_search(layout, family, cap, task, angles)
    ranked = ranked_samples(samples, search.guarded, task)
    area_key = "search_footprint" if task == MIN_AREA else "negative_coverage"
    starts = {s["x"]: s["source"] for s in transfers}
    for s in promising_starts(ranked, START_LIMIT, search.guarded.bounds, area_key=area_key):
        if len(starts) == START_LIMIT:
            break
        starts.setdefault(s["x"], "sobol")
    if len(starts) > START_LIMIT:
        raise ValueError("Transferred starts exceed the declared budget")
    shared, runs, sources = {}, [], {}
    for i, (x, source) in enumerate(starts.items(), 1):
        limit = (LOCAL_LIMIT - len(shared)) // (len(starts) + 1 - i)
        if task == MAX_COVERAGE:
            run, visited = solve_coverage(search.guarded, x, shared, limit)
            for point in visited:
                sources.setdefault(point, {"type": "slsqp_geometry", "start_id": i})
            runs.append({"start_id": i, "start_source": source, **run})
        else:
            run = search.solve({"source": source, "x": x}, None, evaluation_budget=limit, shared_evaluations=shared)
            for p in run["feasible_trace"]:
                sources.setdefault(parameters_vector(p["parameters"]), {"type": "slsqp_geometry", "start_id": i})
            runs.append({k: v for k, v in run.items() if k != "feasible_trace"} | {"evaluation_limit": limit})
    pool = [design_candidate(x, e, sources[x]) for x, e in shared.items() if e["numerically_feasible"]]
    if angles is None:
        pool.extend(p for p in ranked if p["numerically_feasible"])
    transfer_checks = []
    for s in transfers:
        x = s["x"]
        e = evaluate_design(x, search.config)
        margins = {k: v for k, v in e.get("constraint_margins", {}).items() if not k.startswith("panel_")}
        eligible = bool(e["numerically_feasible"] and min(margins.values()) >= 0)
        transfer_checks.append({**s, "eligible_on_original_solve_grid": eligible, "signed_requirement_margins": margins})
        if eligible:
            pool.append(design_candidate(x, e, {"type": s["source"]}))

    if task == MAX_COVERAGE:
        winner, attempts, missed = rank_candidates(search, pool, stop_for_refinement=angles is None)
        trigger = missed["activation"] if missed else None
    else:
        winner, attempts = search.rank_pool([(p["search_footprint"], p["x"], p["source"]) for p in pool])
        trigger = missed_activation(search.checks.values(), search.config.deployment_gammas)
        if winner:
            check = search.checks[parameters_vector(winner["parameters"])]
            winner["worst_coverage"] = check["dense_deployment"]["worst_coverage"]
    if winner:
        winner["signed_coverage_margin_to_38_percent"] = winner["worst_coverage"]["value"] - COVERAGE
        winner["signed_footprint_margin_to_120_cm2"] = PACKAGE_CAP / 100 - winner["folded_footprint"]
    return {"winner": winner, "runs": runs, "checks": list(search.checks.values()), "transfers": transfer_checks,
            "attempts": attempts, "unique_pool_candidates": len({p["x"] for p in pool}),
            "local_geometry_evaluations": len(shared), "local_geometry_failures": sum(not e["geometry_valid"] for e in shared.values()),
            "solve_angles_radians": search.config.deployment_gammas, "off_grid_trigger": trigger}


def objective_order(winner, task):
    if task == MIN_AREA:
        return winner["folded_footprint"], -winner["worst_coverage"]["value"]
    return -winner["worst_coverage"]["value"], winner["folded_footprint"]


def run_case(layout, family, cap, task, samples, transfers, stage):
    first = run_round(layout, family, cap, task, samples, transfers)
    rounds = [first]
    if first["off_grid_trigger"]:
        trigger = first["off_grid_trigger"]["activation_gamma_radians"]
        angles = tuple(sorted((*first["solve_angles_radians"], trigger)))
        extra = [{"source": "first_round_finalist", "x": parameters_vector(first["winner"]["parameters"])}] if first["winner"] else []
        for check in first["checks"]:
            d = check.get("dense_deployment")
            if d and d["worst_coverage"] == first["off_grid_trigger"]:
                extra.append({"source": "off_grid_candidate", "x": parameters_vector(check["parameters"])})
                break
        rounds.append(run_round(layout, family, cap, task, samples, [*transfers, *extra], angles))
    winners = [{**r["winner"], "round": i} for i, r in enumerate(rounds) if r["winner"]]
    winner = min(winners, key=lambda w: objective_order(w, task), default=None)
    return {"layout": layout, "family": family, "cap_cm2": cap, "task": task, "stage": stage,
            "winner": winner, "rounds": rounds}


def cap_pair(layout, cap, task, samples, base, neighbors, stage):
    outcomes = []
    for family in FAMILIES:
        transfers = list(base[family])
        for c in neighbors:
            if c["family"] == family and c["task"] == task and c["winner"]:
                transfers.append({"source": "neighboring_sheet_cap", "source_cap_cm2": c["cap_cm2"],
                                  "x": parameters_vector(c["winner"]["parameters"])})
        if outcomes and outcomes[0]["winner"]:
            transfers.append({"source": "verified_uniform",
                              "x": (*parameters_vector(outcomes[0]["winner"]["parameters"]), 0.0)})
        c = run_case(layout, family, cap, task, samples[family], transfers, stage)
        outcomes.append(c)
        w = c["winner"]
        text = f"{100*w['folded_footprint']:.5f} cm² at {100*w['worst_coverage']['value']:.5f}%" if w else "unresolved"
        print(f"{layout} | {cap:g} | {family} | {task}: {text}", flush=True)
    return outcomes


def qualified(c):
    w = c["winner"]
    return bool(w and w["worst_coverage"]["value"] >= COVERAGE and w["folded_footprint"] <= PACKAGE_CAP / 100)


def recovery_bracket(cells, family):
    caps = sorted({c["cap_cm2"] for c in cells})
    for i, cap in enumerate(caps):
        options = [c for c in cells if c["family"] == family and c["cap_cm2"] == cap and qualified(c)]
        if options:
            best = min(options, key=lambda c: c["winner"]["folded_footprint"])
            return (caps[i - 1] if i else None, cap, best)
    return caps[-1], None, None


def run_series(layout, task, samples, base):
    cells, prev = [], []
    for cap in CAPS:
        prev = cap_pair(layout, cap, task, samples, base, prev, "shared_caps")
        cells.extend(prev)
    return cells


def refine(layout, cells, samples, base):
    extra = []
    for _ in range(MAX_CAP_REFINEMENTS):
        brackets = [recovery_bracket(cells + extra, f)[:2] for f in FAMILIES]
        pending = [(hi - lo, lo, hi) for lo, hi in brackets if lo is not None and hi is not None]
        if not pending:
            break
        _, lo, hi = max(pending)
        cap = (lo + hi) / 2
        neighbors = [c for c in cells + extra if c["cap_cm2"] in (lo, hi)]
        for task in TASKS:
            extra.extend(cap_pair(layout, cap, task, samples, base, neighbors, "cap_refinement"))
    return extra


def run_study(workers):
    started = time.perf_counter()
    base, input_sources = load_starts()
    keys = [(layout, family) for layout in LAYOUTS for family in FAMILIES]
    with ProcessPoolExecutor(max_workers=workers) as executor:
        audits = [executor.submit(verify_pilot, layout, x, expected) for layout, (x, expected) in PILOTS.items()]
        draws = {key: executor.submit(sample_layout, *key, seed) for key, seed in zip(keys, SEEDS)}
        pilots = [task.result() for task in audits]
        for r in pilots:
            if r["verification"]["passed"]:
                base[r["layout"], "nonuniform"].append({"source": "verified_pilot_at_1100", "source_cap_cm2": 1100.,
                                                       "x": r["parameters"]})
            print(f"Pilot {r['layout']}: {'verified' if r['verification']['passed'] else 'rejected'}", flush=True)
        sampled = {key: j.result() for key, j in draws.items()}
        shapes = {layout: {f: sampled[layout, f][0] for f in FAMILIES} for layout in LAYOUTS}
        starts = {layout: {f: base[layout, f] for f in FAMILIES} for layout in LAYOUTS}
        jobs = [executor.submit(run_series, layout, task, shapes[layout], starts[layout])
                for layout in LAYOUTS for task in TASKS]
        grid = [c for job in jobs for c in job.result()]
        jobs = [executor.submit(refine, layout, [c for c in grid if c["layout"] == layout],
                                shapes[layout], starts[layout]) for layout in LAYOUTS]
        refinement = [c for job in jobs for c in job.result()]
    return {"sources": input_sources, "target_size_cm": [10 * s for s in TARGET],
            "target_coverage": COVERAGE, "package_cap_cm2": PACKAGE_CAP, "shared_material_caps_cm2": CAPS,
            "layouts": LAYOUTS, "families": FAMILIES, "budget": {"sobol_shapes": SOBOL_COUNT, "starts_per_round": START_LIMIT,
                      "local_geometry_evaluations_per_round": LOCAL_LIMIT, "extra_caps_per_layout": MAX_CAP_REFINEMENTS},
            "verification_activation_radians": activation_grid(HALF_WIDTH, 401),
            "sampling": [s[1] for s in sampled.values()], "pilots": pilots,
            "grid": grid, "refinement": refinement, "elapsed_seconds": time.perf_counter() - started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output-dir", type=Path, default=Path(OUTPUT_DIR))
    args = parser.parse_args()
    layout_sources = ("layout_sweep", "layout_verification", "compactness_coverage_study", "deployed_coverage_study", "width_material_study")
    if args.output_dir.resolve() in {Path("outputs", p).resolve() for p in layout_sources}:
        parser.error("Choose a separate experiment directory")
    report = run_study(args.workers)
    from .layout_coverage_outputs import save_outputs
    save_outputs(report, args.output_dir)
    print(f"Saved study to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
