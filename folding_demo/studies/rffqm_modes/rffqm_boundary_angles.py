"""Test independent sector-angle inputs at 4×4 Miura boundary vertices."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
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
from folding_demo.config import BottomSectorMiuraConfig, BoundarySectorMiuraConfig
from folding_demo.evaluate import build_model, evaluate_design, parameters_vector
from folding_demo.studies.miura.final_baseline_audit import GAMMAS, NEAR_DEGREES, RELATIVE_GUARD
from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from .rffqm_boundary_lengths import family_configs as length_configs
from .rffqm_boundary_lengths import jobs, lift_e, merge_searches, search_job, select
from .rffqm_design_space import rebuild_check

SOURCE = Path("outputs/rffqm_boundary_lengths/verification.json")
SOURCE_REVISION = "0f6fd277f3a5f47ef4c4b179092f2d2bb6edbfcc"
OUTPUT = Path("outputs/rffqm_boundary_angles")
COMMAND = "conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_angles --workers 6"
SEED = 73171
PILOT_SEED = SEED + 1
PILOT_COUNT = 16
RECOVERY_WINDOW_CM2 = 0.05
RECOVERY_PROBES = 12
ANGLE_SLICES = {"G": slice(9, 15), "H": slice(9, 21)}
FAMILIES = ("G", "H")
STATE_DEGREES = (0., 90., 179.91773, 180.)
ASYMMETRIC_F = (.87, .89, .92, .91, .88, .89, 1.12, 1.13, 1., .1, .04)


def family_configs(family):
    cls = {"G": BottomSectorMiuraConfig, "H": BoundarySectorMiuraConfig}[family]
    return tuple(cls(**(asdict(c) | {"initial": cls.initial, "bounds": cls.bounds})) for c in length_configs("F"))


def lift_f(x):
    delta, split = x[9:]
    return (*x[:9], 0., 0., delta + split, delta - split, 0., 0.)


def lift_g(x):
    return (*x, *(0.,) * 6)


def saved_references():
    raw = (REPOSITORY_ROOT / SOURCE).read_bytes()
    pinned = subprocess.check_output(["git", "show", f"{SOURCE_REVISION}:{SOURCE.as_posix()}"], cwd=REPOSITORY_ROOT)
    if raw != pinned:
        raise ValueError(f"{SOURCE} differs from the pinned source")
    report = json.loads(raw)
    e, f = [next(r for r in report["families"] if r["family"] == family) for family in ("E", "F")]
    recovered = e["independent_recovery"]
    e_check = next(c for c in e["checks"] if c["check_id"] == recovered["check_id"])
    references = {}
    saved = (("F", f["winner"]["verification"]), ("E", e_check))
    for family, prior in saved:
        config, _ = length_configs(family)
        row = prior["original_verification"]["original_evaluation"]
        x = parameters_vector(row["parameters"], config.variable_names)
        check = rebuild_check(x, config)
        if not prior["passed"] or not check["passed"]:
            raise RuntimeError(f"Saved {family} failed the independent replay: {check['rejection_stage']}")
        fresh = check["original_verification"]["original_evaluation"]
        old, new = row["measurements"], fresh["measurements"]
        area = new["folded"]["projected_rectangle_area"]
        np.testing.assert_allclose([area, new["material_area"]],
                                   [old["folded"]["projected_rectangle_area"], old["material_area"]],
                                   rtol=0, atol=1e-10)
        references[family] = {"source": f"saved_{family}", "x": x, "footprint": area,
                              "verification": check, "f_vector": x if family == "F" else lift_e(x)}
        print(f"Rebuilt {family}: {CM**2 * area:.8f} cm² folded, {CM**2 * new['material_area']:.6f} cm² sheet",
              flush=True)
    return references, {"path": str(SOURCE), "revision": SOURCE_REVISION,
                        "sha256": hashlib.sha256(raw).hexdigest(),
                        "uniform_footprint_cm2": report["source_uniform_footprint_cm2"]}


def nesting_checks(references):
    """Prove F→G→H at both saved controls and at nonzero asymmetric offsets."""
    asymmetric_g = (*ASYMMETRIC_F[:9], .007, -.013, .14, .06, -.009, .02)
    cases = [(f"{family}_into_G_and_H", record["f_vector"], lift_f(record["f_vector"]))
             for family, record in references.items()]
    cases += [("asymmetric_F_into_G_and_H", ASYMMETRIC_F, lift_f(ASYMMETRIC_F)),
              ("asymmetric_G_into_H", None, asymmetric_g)]
    configs = {"F": length_configs("F")[0], **{f: family_configs(f)[0] for f in FAMILIES}}
    report = []
    for name, f, g in cases:
        vectors = {"G": g, "H": lift_g(g)}
        if f is not None:
            vectors = {"F": f, **vectors}
        models = [build_model(x, configs[k]) for k, x in vectors.items()]
        errors = []
        for gamma in np.deg2rad(STATE_DEGREES):
            ref = models[0].fold(gamma)
            errors.append(max(float(np.max(np.abs(m.fold(gamma) - ref))) for m in models[1:]))
        measurements = [evaluate_design(x, configs[k])["measurements"] for k, x in vectors.items()]
        np.testing.assert_array_equal(errors, np.zeros(4))
        if any(m != measurements[0] for m in measurements[1:]):
            raise RuntimeError(f"Nesting changes measured geometry ({name})")
        report.append({"name": name, "vectors": vectors, "max_vertex_errors_model_units": errors,
                       "footprint_cm2": CM**2 * measurements[0]["folded"]["projected_rectangle_area"],
                       "material_cm2": CM**2 * measurements[0]["material_area"]})
    return report


def draws(centers, *, pilot=False):
    """One Sobol vector supplies all shared G/H coordinates."""
    count = 4 if pilot else 6
    samples = qmc.Sobol(d=len(BoundarySectorMiuraConfig.variable_names), scramble=True,
                        seed=PILOT_SEED if pilot else SEED).random_base2(count)
    lo, hi = np.asarray(BoundarySectorMiuraConfig.bounds).T
    for i, u in enumerate(samples):
        if pilot or i >= 32:
            source = "broad_from_F" if i % 2 == 0 else "broad_from_E"
            target = lo + (hi - lo) * u
        else:
            source = "near_F" if i < 16 else "near_E"
            span = np.r_[np.full(8, .06), np.deg2rad(2.),
                         np.full(12, np.deg2rad(.75 if i % 16 < 8 else 2.))]
            center = centers[source[-1]]
            target = center if i in (0, 16) else np.clip(center + span * (2 * u - 1), lo, hi)
        yield source, centers[source[-1]], target


def compatibility_check(x, configs):
    checks = {}
    for family, config in configs.items():
        vector = x[:ANGLE_SLICES[family].stop]
        meas = evaluate_design(vector, config)
        checks[family] = {"geometry_valid": meas["geometry_valid"], "failure_reason": meas["failure_reason"]}
    return checks


def compatible(checks):
    return all(check["geometry_valid"] for check in checks.values())


def prepare_starts(centers, configs):
    pilot = [{"seed_design": label[-1], "raw_vector_H": target.tolist(),
              "compatibility": compatibility_check(target, configs)}
             for label, _, target in draws(centers, pilot=True)]
    passed = sum(compatible(p["compatibility"]) for p in pilot)
    # The ray guarantees the exact same shared coordinates for both solves.
    # Check the largest movement first, and record the failed attempts.
    steps = (1., .5, .25, .125, .0625, 0.)
    records, starts = [], {f: [] for f in FAMILIES}
    for i, (category, center, target) in enumerate(draws(centers), 1):
        attempts = []
        for step in steps:
            vector = target if step == 1. else center if step == 0. else center + step * (target - center)
            check = compatibility_check(vector, configs)
            attempts.append({"fraction": step, "compatibility": check})
            if compatible(check):
                for f in FAMILIES:
                    starts[f].append(tuple(map(float, vector[:ANGLE_SLICES[f].stop])))
                break
        else:
            raise RuntimeError(f"Saved compatible seed failed for paired start {i}")
        records.append({"start_id": i, "kind": category, "sampled_H": target.tolist(),
                        "accepted_H": vector.tolist(), "attempts": attempts})
    print(f"Pilot paired compatibility {passed}/{len(pilot)}. "
          f"{sum(len(r['attempts']) > 1 for r in records)} of 64 ordinary pairs needed retries.", flush=True)
    return starts, {"seed": PILOT_SEED, "paired_pass": passed, "points": pilot}, records


def run(output, workers):
    from .rffqm_boundary_angles_outputs import OUTPUT_NAMES, save

    t0 = time.perf_counter()
    protect_inputs(output, OUTPUT_NAMES, (REPOSITORY_ROOT / SOURCE,))
    references, source = saved_references()
    nesting = nesting_checks(references)
    print("F→G→H nesting passed for both controls and asymmetric examples.", flush=True)
    configs = {f: family_configs(f) for f in FAMILIES}
    centers = {k: np.asarray(lift_g(lift_f(v["f_vector"]))) for k, v in references.items()}
    seeds, pilot, preparation = prepare_starts(centers, {f: c[1] for f, c in configs.items()})
    search_start = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as executor:
        tasks = [jobs(f, configs[f][1], seeds[f]) for f in FAMILIES]
        searched = list(executor.map(search_job, [job for pair in zip(*tasks, strict=True) for job in pair]))
        efforts = [merge_searches(searched[i::2]) for i in range(2)]
        del searched
        search_seconds = time.perf_counter() - search_start
        trans_g = [(f"verified_{ref}", tuple(center[:15])) for ref, center in centers.items()]
        trans_h = [(f"verified_{ref}", tuple(center)) for ref, center in centers.items()]
        results = []
        for i, (f, transfers) in enumerate(zip(FAMILIES, (trans_g, trans_h), strict=True)):
            result = select(f, *configs[f], efforts[i], transfers, executor, workers,
                            recovery_window_cm2=RECOVERY_WINDOW_CM2, recovery_probes=RECOVERY_PROBES)
            results.append(result)
            if f == "G" and result["winner"]:
                trans_h.append(("verified_G", lift_g(result["winner"]["x"])))
    report = {"source": source, "references": references, "nesting_checks": nesting, "families": results,
              "start_seed": SEED, "pilot": pilot, "start_preparation": preparation, "command": COMMAND,
              "relative_guard": RELATIVE_GUARD, "recovery_window_cm2": RECOVERY_WINDOW_CM2,
              "max_additional_recovery_checks": RECOVERY_PROBES,
              "standard_collision_gammas_radians": GAMMAS.tolist(), "near_closure_gammas_degrees": NEAR_DEGREES.tolist(),
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "scipy": scipy.__version__, "upstream_commit": UPSTREAM_COMMIT, "workers": workers,
                          "ordinary_search_wall_seconds": search_seconds, "elapsed_seconds": time.perf_counter() - t0}}
    save(report, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    run(args.output_dir, args.workers)


if __name__ == "__main__":
    main()
