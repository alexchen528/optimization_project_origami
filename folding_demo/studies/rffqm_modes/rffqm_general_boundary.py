"""Search absolute 4×4 boundary sectors on the historical and alternate modes."""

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
from scipy.stats import qmc

from folding_demo.adapter import UPSTREAM_COMMIT
from folding_demo.config import GeneralBoundaryConfig, HISTORICAL_SIGNS
from folding_demo.evaluate import build_model, evaluate_design, model_from_parameters
from folding_demo.studies.miura.final_baseline_audit import GAMMAS, NEAR_DEGREES, RELATIVE_GUARD
from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from .rffqm_boundary_lengths import merge_searches, select
from .rffqm_design_space import configs as prior_configs
from .rffqm_design_space import rebuild_check, search_starts
from .rffqm_general_pilot import (MAX_MODES, run_pilot, select_modes,
                                  validate_mixed_example)

REVISION = "96b487fe22c1a8d384a9d11c141598224d391028"
ANGLE_STUDY = Path("outputs/rffqm_boundary_angles/verification.json")
BASELINE = Path("outputs/final_baseline_audit/verification.json")
OUTPUT = Path("outputs/rffqm_general_boundary")
COMMAND = "conda run --no-capture-output -n origami python -m folding_demo.rffqm_general_boundary --workers 6"
SEED = 94323
STARTS_A = 32
STARTS_B = 6
EVALUATIONS_A = 3600
EVALUATIONS_B = 2400
FINALISTS_A = 40
FINALISTS_B = 12
RECOVERY_WINDOW_CM2 = .05


def general_configs():
    return tuple(GeneralBoundaryConfig(**(asdict(c) | {"initial": GeneralBoundaryConfig.initial,
                                                     "bounds": GeneralBoundaryConfig.bounds}))
                 for c in prior_configs("A"))


def saved_controls(original):
    sources = {}

    def read(path):
        raw = (REPOSITORY_ROOT / path).read_bytes()
        committed = subprocess.check_output(["git", "show", f"{REVISION}:{path.as_posix()}"], cwd=REPOSITORY_ROOT)
        if raw != committed:
            raise ValueError(f"{path} differs from the pinned experiment revision")
        sources[str(path)] = {"revision": REVISION, "sha256": hashlib.sha256(raw).hexdigest()}
        return json.loads(raw)

    study = read(ANGLE_STUDY)
    g = next(f for f in study["families"] if f["family"] == "G")
    recovered = next(c for c in g["checks"] if c["check_id"] == g["independent_recovery"]["check_id"])
    uniform = next(c for c in read(BASELINE)["results"] if c["name"] == "window_tight" and c["family"] == "uniform")
    originals = (("G", g["winner"]["verification"]), ("G2", recovered), ("uniform", uniform["winner"]["verification"]))
    references = {}
    for name, old_check in originals:
        old = old_check["original_verification"]
        old_evaluation = old["original_evaluation"]
        model = model_from_parameters(old_evaluation["parameters"])
        x = (*model.left_lengths, *model.bottom_lengths, *map(float, model.boundary_sectors.ravel()))
        direct = build_model(x, original)
        errors = [float(np.max(np.abs(model.fold(gamma) - direct.fold(gamma))))
                  for gamma in np.deg2rad((0., 45., 90., 135., 179.91773, 180.))]
        np.testing.assert_allclose(errors, np.zeros(len(errors)), rtol=0, atol=1e-10)
        verified = rebuild_check(x, original)
        if not old_check["passed"] or not verified["passed"]:
            raise RuntimeError(f"{name} did not reproduce its sampled acceptance: {verified['rejection_stage']}")
        new = verified["original_verification"]
        before, after = old_evaluation["measurements"], new["original_evaluation"]["measurements"]
        area = after["folded"]["projected_rectangle_area"]
        np.testing.assert_allclose(
            [after["material_area"], area, *[new["dense_deployment"][k]["value"] for k in ("worst_width", "worst_length")]],
            [before["material_area"], before["folded"]["projected_rectangle_area"],
             *[old["dense_deployment"][k]["value"] for k in ("worst_width", "worst_length")]], rtol=0, atol=1e-10,
        )
        for k in ("standard_collision_status", "near_closure_status"):
            if verified[k] != old_check[k]:
                raise RuntimeError(f"{name} did not reproduce {k}")
        references[name] = {"source": f"saved_{name}", "x": x, "footprint": area, "verification": verified,
                            "max_vertex_replay_error_by_state": errors}
        print(f"Rebuilt {name}: {area * CM**2:.8f} cm² folded", flush=True)
    return references, sources


def historical_starts(controls, config):
    samples = qmc.Sobol(d=26, scramble=True, seed=SEED).random_base2(5)
    lo, hi = np.asarray(config.bounds).T
    centers = list(controls.values())
    starts, notes = [], []
    for i, u in enumerate(samples):
        center = np.array(centers[i % len(centers)])
        if i < len(centers):
            kind, target = "incumbent", center
        elif i < 16:
            kind = "near"
            target = center + np.r_[np.full(8, .08), np.full(18, np.deg2rad(2))] * (2*u-1)
        elif i < 24:
            kind = "away"
            target = center + np.r_[np.full(8, .35), np.full(18, np.deg2rad(16))] * (2*u-1)
        else:
            kind, target = "absolute_box", lo + (hi-lo)*u
        x, attempts = compatible_start(center, np.clip(target, lo, hi), config)
        starts.append((x, config))
        notes.append({"start_id": i+1, "kind": kind, "attempts": attempts})
    return starts, notes


def compatible_start(center, target, config):
    attempts = []
    for fraction in (1., .5, .25, .125, .0625, 0.):
        x = tuple(map(float, center if fraction == 0. else center + fraction * (target-center)))
        checked = evaluate_design(x, config)
        attempts.append({"fraction": fraction, "failure": checked["failure_reason"]})
        if checked["geometry_valid"]:
            return x, attempts
    raise RuntimeError("Compatible pilot or incumbent seed failed reconstruction")


def mode_starts(mode, guarded, index):
    """Use up to three pilot seeds per mode, then perturb those geometries."""
    seeds = mode[:STARTS_B//2]
    draws = qmc.Sobol(d=26, scramble=True, seed=SEED+index).random_base2(3)
    lo, hi = np.asarray(guarded.bounds).T
    starts, notes = [], []
    for i in range(STARTS_B):
        seed = seeds[i % len(seeds)]
        center = np.array(seed["x"])
        config = replace(guarded, boundary_signs=seed["boundary_signs"],
                         interior_signs=seed["interior_signs"], rotation_signs=seed["rotation_signs"])
        offset = np.r_[np.full(8, .09), np.full(18, np.deg2rad(2))] * (2*draws[i]-1)
        target = center if i < len(seeds) else np.clip(center+offset, lo, hi)
        x, attempts = compatible_start(center, target, config)
        starts.append((x, config))
        notes.append({"start_id": i+1, "pilot_seed_index": seed["seed_index"],
                      "boundary_signs": seed["boundary_signs"], "attempts": attempts})
    return starts, notes


def search_job(job):
    label, i, x, config, budget = job
    pool, runs, keys = search_starts(config, [(i, x)], evaluation_budget=budget)
    runs[0]["boundary_signs"] = config.boundary_signs
    runs[0]["prescribed_interior_signs"] = config.interior_signs
    print(f"{label} start {i}: {len(keys)} evaluations, {len(pool)} guarded feasible", flush=True)
    return pool, runs, keys


def shortlist(pool, limit):
    """Keep up to three separated candidates per start, then rank by area."""
    ordered = sorted(pool.values(), key=lambda p: p["footprint"])
    per_start = {}
    scale = np.r_[np.full(8, 1.5), np.full(18, np.pi)]
    for p in ordered:
        x = np.asarray(p["x"])/scale
        for origin in p["sobol_origins"]:
            previous = per_start.setdefault(origin["start_id"], [])
            if len(previous) < 3 and all(np.max(np.abs(x-q)) > 3e-5 for q, _ in previous):
                previous.append((x, p))
    choices = sorted((p for ps in per_start.values() for _, p in ps), key=lambda p: p["footprint"])
    return dict(list({p["x"]: p for p in choices}.items())[:limit])


def verify_mode(label, original, guarded, starts, combined, transfers, executor, workers, limit):
    """Separate boundary seeds when necessary so saved signs follow every replay."""
    if len({config.boundary_signs for _, config in starts}) != 1:
        raise ValueError("Verification pools must use a single boundary seed assignment")
    pool, effort = combined
    effort["smallest_guarded_footprint"] = min((p["footprint"] for p in pool.values()), default=None)
    finalists = shortlist(pool, limit)
    effort["finalist_shortlist_size"] = len(finalists)
    return select(label, original, guarded, (finalists, effort), transfers, executor, workers,
                  recovery_window_cm2=RECOVERY_WINDOW_CM2)


def run(output, workers):
    from .rffqm_general_boundary_outputs import OUTPUT_NAMES, save, save_pilot

    t0 = time.perf_counter()
    protect_inputs(output, OUTPUT_NAMES, (REPOSITORY_ROOT / ANGLE_STUDY, REPOSITORY_ROOT / BASELINE))
    original, guarded = (replace(c, interior_signs=HISTORICAL_SIGNS) for c in general_configs())
    controls, sources = saved_controls(original)
    vectors = {f: c["x"] for f, c in controls.items()}
    historical = controls["G"]["verification"]["original_verification"]["original_evaluation"]["measurements"]
    rotation = historical["rotation_signs"]
    original, guarded = (replace(c, rotation_signs=rotation) for c in (original, guarded))
    hist_starts, hist_notes = historical_starts(vectors, guarded)
    with ProcessPoolExecutor(max_workers=workers) as executor:
        pilot = run_pilot(vectors, original, executor)
        mixed = validate_mixed_example(pilot, rotation)
        modes = select_modes(pilot, rotation)
        print(f"Pilot covered {len(pilot['assignments'])} assignments. "
              f"Selected {len(modes)} distinct alternate modes; "
              f"mixed-sign physical replay {'passed' if mixed['design'] else 'unresolved'}.", flush=True)
        save_pilot(pilot, output)
        plans = [("A", hist_starts, hist_notes, EVALUATIONS_A, FINALISTS_A)]
        for i, points in enumerate(modes, 1):
            # Each mode uses its most promising boundary seed assignment.
            seed_signs = points[0]["boundary_signs"]
            points = [p for p in points if p["boundary_signs"] == seed_signs]
            starts, notes = mode_starts(points, guarded, i)
            plans.append((f"B{i}", starts, notes, EVALUATIONS_B, FINALISTS_B))
        tasks = [(label, i, x, config, budget) for label, starts, _, budget, _ in plans
                 for i, (x, config) in enumerate(starts, 1)]
        searched = list(executor.map(search_job, tasks))
        results = []
        start = 0
        for label, starts, notes, budget, limit in plans:
            combined = merge_searches(searched[start:start+len(starts)])
            start += len(starts)
            settings = starts[0][1]
            unguarded = replace(original, boundary_signs=settings.boundary_signs,
                                interior_signs=settings.interior_signs, rotation_signs=settings.rotation_signs)
            transfers = [(f"saved_{f}", x) for f, x in vectors.items()] if label == "A" else []
            result = verify_mode(label, unguarded, settings, starts, combined, transfers, executor, workers, limit)
            result.update(start_preparation=notes, evaluation_budget_per_start=budget, max_search_finalists=limit)
            results.append(result)
    report = {"sources": sources, "controls": controls, "pilot": pilot, "mixed_sign_replay": mixed,
              "searches": results, "search_seed": SEED, "command": COMMAND,
              "historical_rotation_signs": rotation, "relative_guard": RELATIVE_GUARD,
              "budget": {"A": STARTS_A*EVALUATIONS_A, "B_maximum": MAX_MODES*STARTS_B*EVALUATIONS_B,
                         "recovery_window_cm2": RECOVERY_WINDOW_CM2},
              "standard_collision_gammas_radians": GAMMAS.tolist(), "near_closure_gammas_degrees": NEAR_DEGREES.tolist(),
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "scipy": scipy.__version__, "upstream_commit": UPSTREAM_COMMIT,
                          "workers": workers, "elapsed_seconds": time.perf_counter()-t0}}
    save(report, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    run(args.output_dir, args.workers)


if __name__ == "__main__":
    main()
