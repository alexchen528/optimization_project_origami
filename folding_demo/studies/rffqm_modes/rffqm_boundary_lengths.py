"""Compare independent bottom and left lengths on the audited 4×4 branch."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import asdict
import hashlib
import io
from itertools import islice
from pathlib import Path
import platform
import subprocess
import time

import numpy as np
import scipy
from scipy.stats import qmc

from folding_demo.adapter import UPSTREAM_COMMIT
from folding_demo.config import IndependentBottomMiuraConfig, IndependentBoundaryMiuraConfig
from folding_demo.evaluate import build_model, evaluate_design, model_from_parameters, parameters_vector
from folding_demo.studies.miura.final_baseline_audit import GAMMAS, NEAR_DEGREES, RELATIVE_GUARD
from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from .rffqm_boundary_lengths_outputs import OUTPUT_NAMES, save, side_deviations
from .rffqm_design_space import configs as prior_configs
from .rffqm_design_space import rebuild_check, search_effort, search_starts
from .rffqm_design_space_outputs import evaluation

SOURCE = Path("outputs/rffqm_design_space/summary.csv")
SOURCE_REVISION = "07c1d3a248d194b895fa0c4a96a2891b188b0f91"
OUTPUT = Path("outputs/rffqm_boundary_lengths")
COMMAND = "conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_lengths --workers 6"
SEED = 61963
STARTS = 64
ENVELOPE = 0.25
RECOVERY_WINDOW_CM2 = 0.01


def family_configs(family, envelope=None):
    pair = prior_configs("D")
    cls = {"E": IndependentBottomMiuraConfig, "F": IndependentBoundaryMiuraConfig}[family]
    return tuple(cls(**(asdict(c) | {"initial": cls.initial, "bounds": cls.bounds,
                                    "max_side_deviation": envelope})) for c in pair)


def lift_d(x):
    a, b, alpha, delta, s, t = x
    bottom = b * np.array([1 + t, 1 + t, 1 - t, 1 - t])
    return (a, *map(float, bottom), alpha, delta, s)


def lift_e(x):
    return (x[0],) * 3 + tuple(x)


def load_source():
    raw = (REPOSITORY_ROOT / SOURCE).read_bytes()
    pinned = subprocess.check_output(["git", "show", f"{SOURCE_REVISION}:{SOURCE.as_posix()}"], cwd=REPOSITORY_ROOT)
    if raw != pinned:
        raise ValueError(f"{SOURCE} differs from the pinned source")
    rows = {r["family"]: r for r in csv.DictReader(io.StringIO(raw.decode("utf-8")))}
    return rows["D"], rows["uniform"], {
        "path": str(SOURCE), "revision": SOURCE_REVISION, "sha256": hashlib.sha256(raw).hexdigest(),
    }


def row_vector(row, family):
    config, _ = prior_configs(family)
    numeric = {k: float(row[k]) for k in config.to_dict()["variable_order"]}
    return parameters_vector(numeric, config.variable_names)


def rebuild_control(row):
    x = row_vector(row, "D")
    check = rebuild_check(x, prior_configs("D")[0])
    if not check["passed"]:
        raise RuntimeError(f"D did not reproduce: {check['rejection_stage']}")
    record = {"x": x, "source": "saved_D", "verification": check}
    result = check["original_verification"]
    fresh = result["original_evaluation"]
    spans = result["dense_deployment"]
    record["footprint"] = fresh["measurements"]["folded"]["projected_rectangle_area"]
    values = {"footprint_cm2": CM**2 * record["footprint"],
              "material_cm2": CM**2 * fresh["measurements"]["material_area"],
              "material_margin_cm2": CM**2 * fresh["constraint_margins"]["material_area"],
              "width_margin_cm": CM * spans["worst_width"]["signed_margin"],
              "length_margin_cm": CM * spans["worst_length"]["signed_margin"]}
    np.testing.assert_allclose(list(values.values()), [float(row[k]) for k in values], rtol=0, atol=1e-8)
    for csv_key, check_key in (("standard_collision", "standard_collision_status"),
                               ("near_closure_collision", "near_closure_status")):
        if row[csv_key] != check[check_key]:
            raise RuntimeError(f"D did not reproduce {csv_key}")
    return record


def nesting_checks(control):
    d = control["x"]
    records = []
    for name, x in (("saved_D", d), ("nonzero_controls", (.85, 1.05, 1., .1, .04, .15))):
        cases = ((x, prior_configs("D")[0]), (lift_d(x), family_configs("E")[0]),
                 (lift_e(lift_d(x)), family_configs("F")[0]))
        models = [build_model(v, c) for v, c in cases]
        errors = []
        for gamma in (0., np.pi / 2, np.deg2rad(179.91773), np.pi):
            ref = models[0].fold(gamma)
            errors.append(max(float(np.max(np.abs(m.fold(gamma) - ref))) for m in models[1:]))
        measured = [evaluate_design(v, c)["measurements"] for v, c in cases]
        np.testing.assert_array_equal(errors, np.zeros(4))
        for value in measured[1:]:
            assert measured[0] == value
        records.append({"name": name, "vectors": [v for v, _ in cases],
                        "max_vertex_errors_model_units": errors,
                        "footprint_cm2": CM**2 * measured[0]["folded"]["projected_rectangle_area"],
                        "material_cm2": CM**2 * measured[0]["material_area"]})
    return records


def paired_starts(d, uniform):
    """Shared entries are exactly paired. The three extra left draws belong to F."""
    rng = qmc.Sobol(d=11, scramble=True, seed=SEED)
    samples = rng.random_base2(6)
    uniform_e = lift_d((*uniform, 0., 0., 0.))
    centers = (np.array(lift_d(d)), np.array(uniform_e))
    lo, hi = np.array(IndependentBottomMiuraConfig.bounds).T
    for i, u in enumerate(samples):
        if i < 32:
            center = centers[i >= 24]
            offsets = np.r_[np.full(5, .07), np.deg2rad([2., 2., 2.])]
            e = np.clip(center + offsets * (2 * u[:8] - 1), lo, hi)
            left = np.clip(center[0] + .07 * (2 * u[8:] - 1), lo[0], hi[0])
            source = "near_D" if i < 24 else "near_uniform"
        else:
            e = lo + (hi - lo) * u[:8]
            e[6:] = np.deg2rad(7.5) * (2 * u[6:8] - 1)
            left = lo[0] + (hi[0] - lo[0]) * u[8:]
            source = "broad"
        yield source, tuple(map(float, e)), tuple(map(float, np.r_[e[0], left, e[1:]]))


def search_job(args):
    name, config, starts = args
    t0 = time.perf_counter()
    result = search_starts(config, starts)
    print(f"{name} starts {starts[0][0]}–{starts[-1][0]} finished in {time.perf_counter() - t0:.1f}s",
          flush=True)
    return result


def merge_searches(chunks):
    pool, runs, distinct = {}, [], set()
    for candidates, records, visited in chunks:
        for x, entry in candidates.items():
            if x in pool:
                pool[x]["sobol_origins"].extend(entry["sobol_origins"])
            else:
                pool[x] = entry
        runs.extend(records)
        distinct.update(visited)
    return pool, search_effort(pool, runs, distinct)


def jobs(family, config, starts):
    indexed = list(enumerate(starts, 1))
    return [(family, config, indexed[i:i + 4]) for i in range(0, len(indexed), 4)]


def check_job(args):
    x, config = args
    return rebuild_check(x, config)


def select(family, original, guarded, search, transfers, executor, workers, *,
           recovery_window_cm2=RECOVERY_WINDOW_CM2, recovery_probes=8):
    pool, effort = search
    started = time.perf_counter()
    checks, transfer_rows = {}, []

    def check_batch(xs):
        verify = [(x, original) for x in dict.fromkeys(xs) if x not in checks]
        for x, check in zip((v[0] for v in verify), executor.map(check_job, verify), strict=True):
            checks[x] = {"check_id": len(checks) + 1, **check}
        return [checks[x] for x in xs]

    checked = check_batch([x for _, x in transfers])
    candidates = dict(pool)
    for (source, x), check in zip(transfers, checked, strict=True):
        transfer_rows.append({"source": source, "check_id": check["check_id"], "passed": check["passed"], "x": x})
        if check["passed"] and candidates.get(x, {}).get("source", "paired_sobol") == "paired_sobol":
            footprint = check["original_verification"]["original_evaluation"]["measurements"]["folded"][
                "projected_rectangle_area"]
            candidates[x] = {"x": x, "source": source, "footprint": footprint,
                             "sobol_origins": pool.get(x, {}).get("sobol_origins", [])}

    def rank(points, label):
        attempts = []
        ordered = iter(sorted(points, key=lambda p: p["footprint"]))
        while batch := list(islice(ordered, workers)):
            for p, check in zip(batch, check_batch([p["x"] for p in batch]), strict=True):
                record = {**p, "check_id": check["check_id"], "passed": check["passed"],
                          "rejection_stage": check["rejection_stage"]}
                attempts.append(record)
                if check["passed"]:
                    return record, attempts
            if len(attempts) % (workers * 4) == 0:
                print(f"{family}: {len(attempts)} {label} candidates checked through "
                      f"{CM**2 * batch[-1]['footprint']:.6f} cm²", flush=True)
        return None, attempts

    winner, ranked = rank(candidates.values(), "ranked")
    repeated, repeat_checks = None, []
    if winner:
        x = winner["x"]
        winner.update(verification=checks[x], guarded_evaluation=evaluate_design(x, guarded))
        chosen_start = winner["sobol_origins"][0]["start_id"] if winner["sobol_origins"] else None
        window = recovery_window_cm2 / CM**2
        repeat_pool = [p for p in pool.values() if p["x"] != x and abs(p["footprint"] - winner["footprint"]) <= window
                       and any(o["start_id"] != chosen_start for o in p["sobol_origins"])]
        # Keep already screened candidates in the record. Limit new repeatability
        # probes to one leading point per distinct start.
        new_repeat, used_starts = [], set()
        for p in sorted(repeat_pool, key=lambda k: abs(k["footprint"] - winner["footprint"])):
            start = next(o["start_id"] for o in p["sobol_origins"] if o["start_id"] != chosen_start)
            if p["x"] not in checks and start not in used_starts and len(new_repeat) < recovery_probes:
                new_repeat.append(p)
                used_starts.add(start)
        repeated, repeat_checks = rank([p for p in repeat_pool if p["x"] in checks] + new_repeat, "repeat")
        print(f"{family}: {CM**2 * winner['footprint']:.8f} cm² from {winner['source']}, "
              f"{len(ranked)} ranked candidates", flush=True)
    else:
        print(f"{family}: unresolved after {len(ranked)} ranked candidates", flush=True)
    return {"family": family, **effort, "transfers": transfer_rows, "checks": list(checks.values()),
            "ranked_checks": ranked, "repeat_checks": repeat_checks, "independent_recovery": repeated,
            "winner": winner, "original_config": original.to_dict(), "guarded_config": guarded.to_dict(),
            "verification_seconds": time.perf_counter() - started}


def envelope_starts(family, winner, paired):
    """Reduce each winning side's deviations toward its mean before retrying."""
    x = np.array(winner["x"])
    slices = (slice(1, 5),) if family == "E" else (slice(0, 4), slice(4, 8))
    for side in slices:
        mean = x[side].mean()
        deviation = x[side] - mean
        x[side] = mean + deviation * min(1., (.249 * mean) / max(1e-12, np.max(abs(deviation))))
    return [tuple(map(float, x)), *(p[1 if family == "E" else 2] for p in paired[:11])]


def bottom_trim_diagnostic(control, recovered):
    """Measure the largest observed bottom shortening at fixed D parameters."""
    if recovered is None:
        return None
    lifted = lift_d(control["x"])
    change = np.asarray(recovered["x"][1:5]) - lifted[1:5]
    segment = int(change.argmin())
    if change[segment] >= 0:
        return None
    x = list(lifted)
    x[1 + segment] = recovered["x"][1 + segment]
    fresh = evaluate_design(x, family_configs("E")[0])
    return {"bottom_segment_zero_based": segment, "old_length_cm": CM * lifted[1 + segment],
            "new_length_cm": CM * x[1 + segment], "geometry_and_measurements": fresh}


def run(output, workers):
    started = time.perf_counter()
    protect_inputs(output, OUTPUT_NAMES, (REPOSITORY_ROOT / SOURCE,))
    row, uniform, source = load_source()
    control = rebuild_control(row)
    nesting = nesting_checks(control)
    d_e = lift_d(control["x"])
    d_f = lift_e(d_e)
    print(f"D replay: {CM**2 * control['footprint']:.8f} cm². Both nesting checks passed.", flush=True)
    paired = list(paired_starts(control["x"], row_vector(uniform, "uniform")))
    standard = {f: family_configs(f) for f in "EF"}
    timer = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as executor:
        work = [jobs(f, standard[f][1], [p[i] for p in paired]) for i, f in enumerate("EF", 1)]
        mixed = [job for pair in zip(*work, strict=True) for job in pair]
        searched = list(executor.map(search_job, mixed))
        efforts = [merge_searches(searched[i::2]) for i in range(2)]
        del searched
        search_seconds = time.perf_counter() - timer
        e = select("E", *standard["E"], efforts[0], [("verified_D", d_e)], executor, workers)
        f_transfers = [("verified_D", d_f)]
        if e["winner"]:
            f_transfers.append(("verified_E", lift_e(e["winner"]["x"])))
        f = select("F", *standard["F"], efforts[1], f_transfers, executor, workers)
        results = [e, f]
        limited_e = None
        for study in (e, f):
            family, winner = study["family"], study["winner"]
            if winner is None or winner["footprint"] >= control["footprint"]:
                continue
            model = model_from_parameters(evaluation(winner)["parameters"])
            if max(side_deviations(model)) <= ENVELOPE + 1e-6:
                if family == "E":
                    limited_e = winner
                continue
            limited = family_configs(family, ENVELOPE)
            tag = family + "_25"
            starts = envelope_starts(family, winner, paired)
            outside = merge_searches(executor.map(search_job, jobs(tag, limited[1], starts)))
            transfers = [("verified_D", d_e if family == "E" else d_f)]
            if family == "F" and limited_e:
                transfers.append(("verified_E_within_envelope", lift_e(limited_e["x"])))
            retry = select(tag, *limited, outside, transfers, executor, workers)
            results.append(retry)
            if family == "E":
                limited_e = retry["winner"]
    report = {"source": source, "source_uniform_footprint_cm2": float(uniform["footprint_cm2"]),
              "control": control, "nesting_checks": nesting, "families": results,
              "bottom_trim_diagnostic": bottom_trim_diagnostic(control, e["independent_recovery"]),
              "command": COMMAND, "seed": SEED, "ordinary_starts_per_family": STARTS,
              "start_kinds": [p[0] for p in paired], "relative_guard": RELATIVE_GUARD,
              "side_mean_deviation_limit": ENVELOPE, "recovery_window_cm2": RECOVERY_WINDOW_CM2,
              "standard_collision_gammas_radians": GAMMAS.tolist(), "near_closure_gammas_degrees": NEAR_DEGREES.tolist(),
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "scipy": scipy.__version__, "upstream_commit": UPSTREAM_COMMIT, "workers": workers,
                          "ordinary_search_wall_seconds": search_seconds, "elapsed_seconds": time.perf_counter() - started}}
    save(report, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    run(args.output_dir, args.workers)


if __name__ == "__main__":
    main()
