"""Width–material mapping and matched-budget search around the 4×4 footprint jump."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace
import hashlib
import io
from pathlib import Path
import subprocess
import time

import numpy as np

from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.layout_search import promising_starts, reference_shapes, size_shape
from .layout_sweep import CAP, FAMILIES, MAX_STARTS, CaseSearch, case_config

WIDTHS = (44.00, 44.1875, 44.25, 44.50, 44.75, 45.00)
CAPS = (CAP * 100, 1050., 1052., 1060., 1075., 1090.)
LAYOUT = (4, 4)
HALF_WIDTH = 5.
REGIONS = ("compact", "large", "equal")
GRID_SAMPLES = 1024
GRID_SEEDS = (310640, 310641)
REFINE_TOLERANCE = 0.5
REFINE_STEPS = 4
SOURCE = "outputs/layout_verification/summary.csv"
SOURCE_COMMIT = "fceb9c705eb7fc9d250ebeea04fc34fad0bf349c"


def region(x):
    return "compact" if x[0] < x[1] else "large" if x[0] > x[1] else "equal"


def load_reference():
    raw = (REPOSITORY_ROOT / SOURCE).read_bytes()
    expected = subprocess.check_output(["git", "show", f"{SOURCE_COMMIT}:{SOURCE}"], cwd=REPOSITORY_ROOT)
    if raw != expected:
        raise ValueError("Layout verification summary differs from the committed input")
    rows = {(float(r["minimum_width_cm"]), r["family"]): r
            for r in csv.DictReader(io.StringIO(raw.decode()))
            if (r["panel_rows"], r["panel_columns"], r["activation_half_width_degrees"]) == ("4", "4", "5.0")
            and r["study"] == "width_study" and r["status"] == "verified design found"}
    return rows, {"path": SOURCE, "commit": SOURCE_COMMIT, "sha256": hashlib.sha256(raw).hexdigest()}


def reference_parameters(row):
    x = (float(row["a_cm"]) / 10, float(row["b_cm"]) / 10, float(np.deg2rad(float(row["alpha_degrees"]))))
    return x if row["family"] == "uniform" else (*x, float(np.deg2rad(float(row["delta_degrees"]))))


def study_search(width, cap, family):
    search = CaseSearch(LAYOUT, width, HALF_WIDTH, family, ())
    search.config = replace(search.config, max_material_area=cap / 100)
    search.guarded = replace(search.guarded, max_material_area=(cap / 100) * (1 - RELATIVE_GUARD))
    return search


def scaled_reference(row):
    x = reference_parameters(row)
    factor = 44.25 * (1 + RELATIVE_GUARD) / float(row["worst_deployed_width_cm"])
    scaled = (x[0] * factor, x[1] * factor, *x[2:])
    search = study_search(44.25, 1052, "uniform")
    check = search.verify(scaled)
    return {"reference_parameters": x, "reference_worst_width_cm": float(row["worst_deployed_width_cm"]),
            "scale_factor": factor, "target_width_cm": 44.25, "cap_cm2": 1052,
            "winner": search.winner(check, {"source": "scaled_reference"}, 1) if check["passed"] else None,
            "verification": check}


def sampling(family, seed):
    config = case_config(LAYOUT, WIDTHS[0], HALF_WIDTH, family)
    shapes, failures = reference_shapes(replace(config, enforce_panel_limits=False), GRID_SAMPLES, seed)
    return shapes, {"family": family, "seed": seed, "valid": len(shapes), "failures": failures}


def switches(run):
    previous = region(run["start"]["x"])
    changes = []
    for step in run["history"]:
        current = region(parameters_vector(step))
        if current != previous:
            changes.append({"from": previous, "to": current, **step})
        previous = current
    return changes


def search_pool(search, sized, transfers=(), *, local_budget=None):
    """Share start selection and ranked numerical candidates across the study."""
    pool = [(s["scaled_area"], s["x"], {"source": s["source"], "sample": s["sample"]})
            for s in sized if s["numerically_feasible"]]
    starts = [*promising_starts(sized, MAX_STARTS, search.guarded.bounds), *transfers]
    starts = list({s["x"]: s for s in reversed(starts)}.values())[::-1]
    shared, transfer_results = {}, []
    for i, start in enumerate(starts):
        options = {}
        if local_budget is not None:
            options = {"evaluation_budget": (local_budget - len(shared)) // (len(starts) - i),
                       "shared_evaluations": shared}
        if start["source"] not in ("sobol", "differential_evolution"):
            e = evaluate_design(start["x"], search.config)
            if e["geometry_valid"]:
                area = e["measurements"]["folded"]["projected_rectangle_area"]
                margins = {k: v for k, v in e["constraint_margins"].items() if not k.startswith("panel_")}
                # Rebuild at the original thresholds in rank order. A known
                # passing transfer can lie outside the guard at the new cap.
                if e["numerically_feasible"] and min(margins.values()) >= 0:
                    pool.append((area, start["x"], {k: v for k, v in start.items() if k != "x"}))
            else:
                margins = None
            transfer_results.append({**start, "target_numerically_feasible": e["numerically_feasible"],
                                     "original_signed_requirement_margins": margins, "failure_reason": e["failure_reason"]})
        run = search.solve(start, GRID_SAMPLES if local_budget is None else None, **options)
        pool.extend((r["folded_footprint"], parameters_vector(r["parameters"]),
                     {"source": "slsqp", "start_id": run["start_id"], "start_source": start["source"],
                      "evaluation_index": r["evaluation_index"]}) for r in run["feasible_trace"])
    return pool, transfer_results, shared


def summarize_search(search):
    return {"starts": [{k: v for k, v in run.items() if k != "feasible_trace"} |
                       {"region_switches": switches(run),
                        "best_guarded_footprint": min((r["folded_footprint"] for r in run["feasible_trace"]), default=None)}
                       for run in search.solves.values()],
            "checks": list(search.checks.values())}


def grid_family(width, cap, family, shapes, transfers, uniform=None):
    search = study_search(width, cap, family)
    sized = [size_shape(s, search.guarded, HALF_WIDTH) for s in shapes]
    pool, tried, _ = search_pool(search, sized, transfers)
    paired = None
    if uniform:
        x = (*parameters_vector(uniform["parameters"]), 0.)
        check = search.verify(x)
        paired = {"check_id": check["check_id"], "passed": check["passed"]}
        pool.append((uniform["folded_footprint"], x, {"source": "paired_uniform"}))
    regions, attempts = {}, {}
    for name in REGIONS:
        regions[name], attempts[name] = search.rank_pool([p for p in pool if region(p[1]) == name])
    winner = min((v for v in regions.values() if v), key=lambda w: w["folded_footprint"], default=None)
    return {"family": family, "winner": winner, "regions": regions, "attempts": attempts,
            "winner_region": region(parameters_vector(winner["parameters"])) if winner else None,
            "guarded_sobol_candidates": sum(s["numerically_feasible"] for s in sized),
            "unique_ranked_candidates": len({p[1] for p in pool}), "transfers": tried,
            "paired_uniform": paired, **summarize_search(search)}


def prior_starts(width, family, reference, scaled):
    starts = []
    for name in ("compact", "large"):
        rows = [r for (w, f), r in reference.items()
                if f == family and region(reference_parameters(r)) == name]
        row = min(rows, key=lambda r: abs(float(r["minimum_width_cm"]) - width))
        starts.append({"x": reference_parameters(row), "source": f"committed_{name}",
                       "from_width_cm": float(row["minimum_width_cm"]), "from_cap_cm2": CAPS[0]})
    if scaled:
        x = parameters_vector(scaled["parameters"])
        starts.append({"x": x if family == "uniform" else (*x, 0.), "source": "scaled_reference",
                       "from_width_cm": 44.25, "from_cap_cm2": 1052.})
    return starts


def neighbor_starts(cell, family):
    return [{"x": parameters_vector(w["parameters"]), "source": f"neighbor_{name}",
             "from_width_cm": cell["width_cm"], "from_cap_cm2": cell["cap_cm2"]}
            for name, w in cell["families"][family]["regions"].items() if w]


def grid_pair(width, cap, shapes, starts, stage):
    outcomes = {}
    for family in FAMILIES:
        outcomes[family] = grid_family(width, cap, family, shapes[family], starts[family],
                                       outcomes.get("uniform", {}).get("winner"))
    return {"width_cm": width, "cap_cm2": cap, "stage": stage, "families": outcomes}


def recovery_bracket(cells, family):
    ordered = sorted(cells, key=lambda c: c["cap_cm2"])
    for i, cell in enumerate(ordered):
        if cell["families"][family]["regions"]["compact"]:
            return (ordered[i - 1]["cap_cm2"] if i else None, cell["cap_cm2"])
    return ordered[-1]["cap_cm2"], None


def refine_width(width, cells, shapes, base):
    extra = []
    for _ in range(REFINE_STEPS):
        brackets = [recovery_bracket(cells + extra, f) for f in FAMILIES]
        pending = [(hi - lo, lo, hi) for lo, hi in brackets if lo is not None and hi is not None
                   and hi - lo > REFINE_TOLERANCE]
        if not pending:
            break
        _, lo, hi = max(pending)
        cap = (hi + lo) / 2
        neighbors = [c for c in cells + extra if c["cap_cm2"] in (lo, hi)]
        starts = {f: [*base[f], *(s for c in neighbors for s in neighbor_starts(c, f))] for f in FAMILIES}
        extra.append(grid_pair(width, cap, shapes, starts, "refinement"))
    return extra


def run_study(workers):
    from .width_material_solver import run_trial, SOLVER_CASES, SOLVER_SEEDS, METHODS

    started = time.perf_counter()
    reference, source = load_reference()
    scale = scaled_reference(reference[44.1875, "uniform"])
    print(f"Scaling check: {'verified' if scale['winner'] else 'unresolved'}", flush=True)
    base = {width: {f: prior_starts(width, f, reference, scale["winner"]) for f in FAMILIES}
            for width in WIDTHS}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        samples = {f: executor.submit(sampling, f, seed) for f, seed in zip(FAMILIES, GRID_SEEDS)}
        trials = [executor.submit(run_trial, width, cap, method, seed)
                  for width, cap in SOLVER_CASES for method in METHODS for seed in SOLVER_SEEDS]
        measured = {f: task.result() for f, task in samples.items()}
        shapes = {f: pair[0] for f, pair in measured.items()}
        grid = {}
        for diagonal in range(len(WIDTHS) + len(CAPS) - 1):
            jobs = {}
            for i, width in enumerate(WIDTHS):
                j = diagonal - i
                if not 0 <= j < len(CAPS):
                    continue
                neighbors = [grid[key] for key in ((i - 1, j), (i, j - 1)) if key in grid]
                starts = {f: [*base[width][f], *(s for c in neighbors for s in neighbor_starts(c, f))]
                          for f in FAMILIES}
                jobs[i, j] = executor.submit(grid_pair, width, CAPS[j], shapes, starts, "shared_grid")
            grid.update({key: task.result() for key, task in jobs.items()})
            print(f"Shared grid: {len(grid)}/{len(WIDTHS) * len(CAPS)} width/cap pairs", flush=True)
        jobs = {w: executor.submit(refine_width, w, [grid[i, j] for j in range(len(CAPS))], shapes, base[w])
                for i, w in enumerate(WIDTHS)}
        refined = [cell for task in jobs.values() for cell in task.result()]
        results = [task.result() for task in trials]
    print(f"Tested {len(refined)} extra width/cap pairs and completed {len(results)} solver trials", flush=True)
    return {"reference": source, "scaling_check": scale, "widths_cm": WIDTHS, "shared_caps_cm2": CAPS,
            "sampling": [pair[1] for pair in measured.values()], "grid": list(grid.values()),
            "refinement": refined, "solver_trials": results, "elapsed_seconds": time.perf_counter() - started}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/width_material_study"))
    args = parser.parse_args()
    if args.output_dir.resolve() in {Path(p).resolve() for p in ("outputs/layout_sweep", "outputs/layout_verification")}:
        parser.error("Choose a separate experiment directory")
    report = run_study(args.workers)
    from .width_material_outputs import save_outputs
    save_outputs(report, args.output_dir)
    print(f"Saved study to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
