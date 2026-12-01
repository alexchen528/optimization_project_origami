"""Independent rechecks, minimum-material diagnostics, and 4×4 width continuation."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import platform
import subprocess
import time

from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.adapter import UPSTREAM_COMMIT
from folding_demo.evaluate import evaluate_design, parameters_dict, parameters_vector
from folding_demo.layout_search import promising_starts, reference_shapes, size_shape
from .layout_sweep import CAP, FAMILIES, MAX_STARTS, CaseSearch, case_config

REFERENCE_COMMIT = "2cece285a2c23b3ef00761ba875c7cca892fe98b"
REFERENCE_DIR = "outputs/layout_sweep"
SAMPLES = 4096
# Disjoint seeds for all layout/family/sequence combinations.
SEEDS = (260700, 260701, 260702)
ZOOM_LAYOUT = (4, 4)
ZOOM_WINDOW = 5.0
WIDTHS = tuple(42.5 + i / 4 for i in range(11))
CONTROL = 40.0
JUMP_FRACTION = 0.20


def load_reference():
    inputs = {}
    for file in ("summary.csv", "report.json"):
        path = f"{REFERENCE_DIR}/{file}"
        raw = (REPOSITORY_ROOT / path).read_bytes()
        committed = subprocess.check_output(["git", "show", f"{REFERENCE_COMMIT}:{path}"], cwd=REPOSITORY_ROOT)
        if raw != committed:
            raise ValueError(f"{path} differs from the committed sweep")
        inputs[file] = raw
    rows = {(tuple(int(row[k]) for k in ("panel_rows", "panel_columns")),
             float(row["minimum_width_cm"]), float(row["activation_half_width_degrees"]), row["family"]): row
            for row in csv.DictReader(io.StringIO(inputs["summary.csv"].decode()))}
    cases = {(tuple(c[k] for k in ("panel_rows", "panel_columns")), c["minimum_width_cm"],
              c["activation_half_width_degrees"], c["family"]): c
             for c in json.loads(inputs["report.json"])["cases"]}
    missing = sorted(key for key, row in rows.items() if row["status"] == "no verified design found")
    return rows, cases, missing, {"commit": REFERENCE_COMMIT,
                                  "sha256": {k: hashlib.sha256(v).hexdigest() for k, v in inputs.items()}}


def transfer_candidates(key, saved):
    """Nearest lower/upper width in-window and closest width in the other window."""
    layout, width, half, family = key
    peers = [k for k in saved if k[0] == layout and k[3] == family and k != key]
    groups = ([k for k in peers if k[2] == half and k[1] < width],
              [k for k in peers if k[2] == half and k[1] > width],
              [k for k in peers if k[2] != half])
    neighbors = [min(group, key=lambda k: (abs(k[1] - width), k[1])) for group in groups if group]
    starts = []
    for other in neighbors:
        cell = saved[other]
        origin = {"source_width_cm": other[1], "source_activation_half_width": other[2]}
        if cell["winner"]:
            starts.append({"x": parameters_vector(cell["winner"]["parameters"]),
                           "source": "committed_verified_neighbor", **origin})
        callbacks = (entry for run in cell["solves"] for entry in run["history"] if entry["geometry_valid"])
        closest = min(callbacks, key=lambda r: (r["max_normalized_violation"], r["folded_footprint"]), default=None)
        if closest is not None:
            starts.append({"x": parameters_vector(closest), "source": "committed_numerical_neighbor", **origin})
    same = saved.get(key, {}).get("winner")
    if same:
        starts.insert(0, {"x": parameters_vector(same["parameters"]), "source": "committed_same_target"})
    return starts


def sample_references(layout, family, seed):
    config = case_config(layout, CONTROL, ZOOM_WINDOW, family)
    return reference_shapes(replace(config, enforce_panel_limits=False), SAMPLES, seed)


def new_search(key, stage):
    layout, width, half, family = key
    if stage == "min_material":
        # Each convex quadrilateral splits into two triangles, each <=2 unit²
        # at the upper edge bound. Five units per panel is safely redundant.
        return CaseSearch(layout, width, half, family, (), objective_metric="material_area",
                          material_ceiling=5 * layout[0] * layout[1])
    return CaseSearch(layout, width, half, family, ())


def numerical_row(e):
    m = e["measurements"]
    return {"geometry_valid": e["geometry_valid"], "numerically_feasible": e["numerically_feasible"],
            "max_normalized_violation": e["max_normalized_violation"], "reason": e["failure_reason"],
            "folded_footprint": m["folded"]["projected_rectangle_area"] if m else None,
            "material_area": m["material_area"] if m else None,
            "signed_requirement_margins": {k: v for k, v in e.get("constraint_margins", {}).items()
                                          if not k.startswith("panel_")}}


def search_group(search, label, *, shapes=(), starts=(), seed=None, uniform=None):
    metric = search.objective_metric
    area_key = "scaled_material" if metric == "material_area" else "scaled_area"
    sized = [size_shape(s, search.guarded, search.half_width) for s in shapes]
    pool = [(s[area_key], s["x"], {"source": "sobol", "sample": s["sample"], "seed": seed})
            for s in sized if s["numerically_feasible"]]
    runs, transfers = [], []
    chosen = promising_starts(sized, MAX_STARTS, search.guarded.bounds, area_key=area_key) if sized else starts
    seen = set()
    for start in chosen:
        x = start["x"]
        if seed is None:
            # Measurements at the target are preserved even for infeasible transfers.
            transfer = numerical_row(evaluate_design(x, search.config))
            transfers.append({**start, "target": transfer})
        if x in seen:
            continue
        seen.add(x)
        run = search.solve({**start, "seed": seed, "group": label}, SAMPLES if seed is not None else None)
        runs.append(run["start_id"])
        pool.extend((r[metric], parameters_vector(r["parameters"]),
                     {"source": "slsqp", "start_id": run["start_id"], "seed": seed,
                      "start_source": start["source"], "evaluation_index": r["evaluation_index"]})
                    for r in run["feasible_trace"])

    pair_check = None
    if uniform:
        x = (*parameters_vector(uniform["parameters"]), 0.0)
        check = search.verify(x)
        pair_check = {"check_id": check["check_id"], "passed": check["passed"]}
        pool.append((uniform[metric], x, {"source": "verified_uniform_delta_zero"}))
    winner, attempts = search.rank_pool(pool)
    numerical = min(pool, key=lambda p: p[0], default=None)
    return {"group": label, "seed": seed, "start_ids": runs, "transfers": transfers,
            "reference_shapes_valid": len(sized), "scaled_shapes_feasible": sum(s["numerically_feasible"] for s in sized),
            "numerical_candidates_unique": len({x for _, x, _ in pool}),
            "best_numerical": {"objective": numerical[0], "parameters": parameters_dict(numerical[1]),
                               "source": numerical[2]} if numerical else None,
            "attempts": attempts, "uniform_candidate": pair_check, "winner": winner}


def collect(search, key, stage, groups):
    runs = []
    for run in search.solves.values():
        best = min(run["feasible_trace"], key=lambda r: r[search.objective_metric], default=None)
        runs.append({k: v for k, v in run.items() if k != "feasible_trace"} | {"best_numerical": best})
    candidates = [g for g in groups if g["winner"]]
    chosen = min(candidates, key=lambda g: g["winner"][search.objective_metric], default=None)
    return {"key": key, "stage": stage, "objective": search.objective_metric,
            "diagnostic_ceiling": search.config.max_material_area if stage == "min_material" else None,
            "groups": groups, "winner": chosen["winner"] if chosen else None,
            "winner_group": chosen["group"] if chosen else None,
            "starts": runs, "checks": list(search.checks.values())}


def run_case(key, stage, sequences, transfers, uniform=None):
    search = new_search(key, stage)
    groups = [search_group(search, f"sobol_{seed}", shapes=shapes, seed=seed) for seed, shapes in sequences]
    if transfers:
        groups.append(search_group(search, "transferred_starts", starts=transfers))
    if uniform:
        groups.append(search_group(search, "paired_uniform_candidate", uniform=uniform))
    result = collect(search, key, stage, groups)
    winner = result["winner"]
    if stage == "min_material" and winner and winner["material_area"] <= CAP:
        original = new_search(key, "original_cap")
        check = original.verify(parameters_vector(winner["parameters"]))
        result["original_cap_recheck"] = check
        if check["passed"]:
            result["recovered"] = original.winner(check, {"source": "minimum_material_diagnostic"}, 1)
    return result


def warm_sweep(family, direction, x, widths):
    outcomes = []
    for width in widths:
        key = (ZOOM_LAYOUT, width, ZOOM_WINDOW, family)
        searches = run_case(key, direction, (), ({"source": direction, "x": x},))
        if searches["winner"]:
            x = parameters_vector(searches["winner"]["parameters"])
        outcomes.append(searches)
    return outcomes


def pool_outcomes(outcomes):
    """Select the verified footprint minimum and keep separate continuation outcomes."""
    groups = {}
    for row in outcomes:
        groups.setdefault(row["key"], []).append(row)
    best = {}
    for key, values in groups.items():
        winner = min((r for r in values if r["winner"]),
                     key=lambda r: r["winner"]["folded_footprint"], default=None)
        best[key] = winner
    return best


def largest_jump(best, family, widths):
    """An adjacent increase over 20% triggers one set of quarter-interval probes."""
    steps = []
    for lo, hi in zip(widths, widths[1:]):
        a, b = (best.get((ZOOM_LAYOUT, w, ZOOM_WINDOW, family)) for w in (lo, hi))
        if a and b:
            steps.append((b["winner"]["folded_footprint"] / a["winner"]["folded_footprint"] - 1, lo, hi))
    return max(steps, default=(0.0, None, None))


def run_study(workers):
    started = time.perf_counter()
    baseline, saved, missing, reference = load_reference()
    layouts = sorted({key[0] for key in missing} | {ZOOM_LAYOUT})
    sampling, sequences = [], {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        tasks = {}
        for i, layout in enumerate(layouts):
            for j, family in enumerate(FAMILIES):
                tasks[layout, family] = [(seed + 10 * i + 100 * j,
                                          executor.submit(sample_references, layout, family, seed + 10 * i + 100 * j))
                                         for seed in SEEDS]
        for (layout, family), jobs in tasks.items():
            sequences[layout, family] = []
            for seed, job in jobs:
                shapes, failures = job.result()
                sequences[layout, family].append((seed, shapes))
                sampling.append({"layout": layout, "family": family, "seed": seed,
                                 "valid": len(shapes), "geometry_failures": failures})
            print(f"Sampled {layout} {family}: {[len(s) for _, s in sequences[layout, family]]}", flush=True)

        def submit(key, stage, uniform=None, extra=()):
            transfers = transfer_candidates(key, saved) + list(extra)
            return executor.submit(run_case, key, stage, sequences[key[0], key[3]], transfers, uniform)

        def resolve(jobs, stage):
            results = {key: job.result() for key, job in jobs.items()}
            print(f"{stage}: {sum(r['winner'] is not None for r in results.values())}/{len(results)} verified", flush=True)
            return results

        zoom_keys = [(ZOOM_LAYOUT, w, ZOOM_WINDOW, f) for w in (CONTROL, *WIDTHS) for f in FAMILIES]
        capped_u = {key: submit(key, "original_cap") for key in missing if key[3] == "uniform"}
        warm = [executor.submit(warm_sweep, f, direction,
                                parameters_vector(saved[ZOOM_LAYOUT, points[0], ZOOM_WINDOW, f]["winner"]["parameters"]),
                                points)
                for f in FAMILIES for direction, points in (("warm_up", WIDTHS), ("warm_down", WIDTHS[::-1]))]
        zoom_jobs = {key: submit(key, "independent_width") for key in zoom_keys}
        capped = resolve(capped_u, "Original cap uniform")
        capped.update(resolve({key: submit(key, "original_cap", capped[(*key[:3], "uniform")]["winner"])
                               for key in missing if key[3] == "nonuniform"}, "Original cap nonuniform"))
        remaining = [key for key in missing if capped[key]["winner"] is None]

        def diagnostic(key, uniform=None):
            returns = [r for r in capped[key]["starts"] if r["returned_parameters"] and
                       r["returned_max_normalized_violation"] is not None]
            best = min(returns, key=lambda r: r["returned_max_normalized_violation"], default=None)
            extra = ({"source": "best_capped_return", "x": parameters_vector(best["returned_parameters"])},) if best else ()
            return submit(key, "min_material", uniform, extra)

        diag = resolve({key: diagnostic(key) for key in remaining if key[3] == "uniform"}, "Minimum sheet uniform")
        diag.update(resolve({key: diagnostic(key, (diag.get((*key[:3], "uniform")) or
                                                   capped[(*key[:3], "uniform")])["winner"])
                             for key in remaining if key[3] == "nonuniform"}, "Minimum sheet nonuniform"))
        zoom = list(resolve(zoom_jobs, "Independent width sweep").values())
        zoom.extend(row for task in warm for row in task.result())
        best = pool_outcomes(zoom)
        pre_refinement = {f: largest_jump(best, f, WIDTHS) for f in FAMILIES}
        probes = sorted({lo + (hi - lo) * i / 4 for fraction, lo, hi in pre_refinement.values()
                         if fraction >= JUMP_FRACTION for i in (1, 2, 3)})
        jobs = {}
        for w in probes:
            lower = max(x for x in WIDTHS if x < w)
            upper = min(x for x in WIDTHS if x > w)
            for family in FAMILIES:
                key = (ZOOM_LAYOUT, w, ZOOM_WINDOW, family)
                bracket_starts = [{"source": label, "x": parameters_vector(row["winner"]["parameters"]),
                                   "source_width_cm": endpoint}
                                  for label, endpoint in (("refine_from_lower", lower), ("refine_from_upper", upper))
                                  if (row := best.get((ZOOM_LAYOUT, endpoint, ZOOM_WINDOW, family)))]
                jobs[key] = submit(key, "refined_width", extra=bracket_starts)
        zoom.extend(resolve(jobs, "Refined width sweep").values())
        # Explicitly rebuild each verified uniform choice at delta=0 for the matching
        # nonuniform target, including after continuation and refinement.
        jobs = {(*key[:3], "nonuniform"): executor.submit(run_case, (*key[:3], "nonuniform"),
                                                         "paired_width", (), (), row["winner"])
                for key, row in pool_outcomes(zoom).items() if key[3] == "uniform" and row}
        zoom.extend(resolve(jobs, "Paired uniform width checks").values())

    comparisons = []
    verified_width = pool_outcomes(zoom)
    for width in sorted({CONTROL, *WIDTHS, *probes}):
        results = [verified_width.get((ZOOM_LAYOUT, width, ZOOM_WINDOW, f)) for f in FAMILIES]
        u, n = [r["winner"]["folded_footprint"] if r else None for r in results]
        old = baseline.get((ZOOM_LAYOUT, width, ZOOM_WINDOW, "nonuniform"), {})
        comparisons.append({"width_cm": width, "savings_percent": 100 * (1 - n / u) if u and n else None,
                            "committed_savings_percent": float(old["nonuniform_savings_percent"]) if old else None})
    return {"reference": reference, "python": platform.python_version(), "upstream_commit": UPSTREAM_COMMIT,
            "material_cap_cm2": 100 * CAP, "samples_per_seed": SAMPLES, "starts_per_seed": MAX_STARTS,
            "sampling": sampling, "original_cap": list(capped.values()), "min_material": list(diag.values()),
            "width_study": zoom, "width_comparisons": comparisons,
            "refinement_threshold_fraction": JUMP_FRACTION, "initial_jump_brackets": pre_refinement,
            "refined_widths_cm": probes,
            "final_jump_brackets": {f: largest_jump(verified_width, f, sorted([*WIDTHS, *probes])) for f in FAMILIES},
            "elapsed_seconds": time.perf_counter() - started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/layout_verification"))
    args = parser.parse_args()
    if args.output_dir.resolve() == Path(REFERENCE_DIR).resolve():
        parser.error("Choose a separate directory from the committed sweep")
    report = run_study(args.workers)
    from .layout_verification_outputs import save_outputs
    save_outputs(report, args.output_dir)
    print(f"Saved follow-up to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
