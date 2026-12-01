"""Local KKT prices and verified span reoptimizations for the compact 4×4 design."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import subprocess
import time

import numpy as np

from folding_demo.adapter import MiuraDemo
from folding_demo.deployment import check_deployment_window
from folding_demo.studies.miura.deployment_window_study import RELATIVE_GUARD
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from .material_threshold_study import inverse_search, measured_design
from .width_material_study import HALF_WIDTH

SOURCE = "outputs/material_threshold_study/report.json"
SOURCE_COMMIT = "509e33647c17c35451c06b1aae20d8f35425da9f"
OUTPUT = Path("outputs/constraint_sensitivity_study")
SOURCE_TARGETS = (.3795, .38, .3805)
STEPS = (1e-4, 1e-5, 1e-6)
COVERAGE = .38
GEOMETRY_BUDGET = 2400
# Equivalence tolerance applied to derivatives in normalized row/column units.
CORNER_GRADIENT_TOL = 1e-7
DESIGN_NAMES = ("a", "b", "alpha", "delta")
ACTIVE_NAMES = ("width_cm", "length_cm", "coverage_pp", "corner_upper_slack_deg")


def load_source():
    raw = (REPOSITORY_ROOT / SOURCE).read_bytes()
    if raw != subprocess.check_output(["git", "show", f"{SOURCE_COMMIT}:{SOURCE}"], cwd=REPOSITORY_ROOT):
        raise ValueError("Material threshold report differs from its committed version")
    prior = json.loads(raw)
    winners = {c["coverage_requirement"]: c["winner"] for c in prior["cases"]}
    if any(not winners.get(t) for t in SOURCE_TARGETS):
        raise ValueError("Expected all three saved verified coverage designs")
    alternate = next(r["design"] for r in prior["references"] if r["cap_cm2"] == 1086.875
                     and r["task"] == "minimize_footprint_at_38_percent")
    return winners, alternate, {"commit": SOURCE_COMMIT, "path": SOURCE, "sha256": hashlib.sha256(raw).hexdigest()}


def span_search(width_step_mm=0, length_step_mm=0, coverage=COVERAGE):
    search = inverse_search(coverage)
    base = search.config
    # One normalized length unit is 10 cm = 100 mm. Registration uses the
    # separate coverage_target property, which is identical in all cases.
    width = base.min_width + width_step_mm / 100
    length = base.min_length + length_step_mm / 100
    search.config = replace(base, min_width=width, min_length=length)
    search.guarded = replace(search.guarded, min_width=width * (1 + RELATIVE_GUARD),
                             min_length=length * (1 + RELATIVE_GUARD))
    return search


def rebuild_saved(coverage, w):
    search = span_search(coverage=coverage)
    check = search.verify(parameters_vector(w["parameters"]))
    m = measured_design(search, check) if check["passed"] else None
    old_corner = 80 - min(v for k, v in w["original_physical_margins"]["panel_margins_cm_or_degrees"].items()
                          if "_corner_" in k and k.endswith("_upper"))
    new_corner = check["original_evaluation"]["measurements"]["flat_mesh_features"]["maximum_acute_corner_angle_degrees"]
    differences = {"material_cm2": 100*(m["material_area"] - w["material_area"]),
                   "footprint_cm2": 100*(m["folded_footprint"] - w["folded_footprint"]),
                   "worst_width_cm": m["worst_width"]["centimeters"] - w["worst_width"]["centimeters"],
                   "worst_length_cm": m["worst_length"]["centimeters"] - w["worst_length"]["centimeters"],
                   "worst_coverage_pp": 100*(m["worst_coverage"]["value"] - w["worst_coverage"]["value"]),
                   "max_corner_deg": new_corner - old_corner} if m else None
    return {"coverage": coverage, "winner": m, "verification": check,
            "max_corner_deg": new_corner, "differences": differences}


def physical_metrics(x, config, corner_keys):
    """Measure the objective, sampled extrema, and each active corner's slack."""
    e = evaluate_design(x, config)
    if not e["geometry_valid"]:
        raise ValueError(e["failure_reason"])
    dense = check_deployment_window(x, config, HALF_WIDTH)
    if dense["geometry_failures"]:
        raise ValueError(dense["geometry_failures"])
    width, length, coverage = (dense[k] for k in ("worst_width", "worst_length", "worst_coverage"))
    values = [100 * e["measurements"]["material_area"], width["centimeters"], length["centimeters"],
              100 * coverage["value"], *(float(np.rad2deg(e["constraint_margins"][k])) for k in corner_keys)]
    model = MiuraDemo(*x)
    endpoints = {}
    for i, (name, dim) in enumerate((("width", width), ("length", length))):
        v = model.fold(dim["activation_gamma_radians"])[:, i]
        endpoints[name] = [np.flatnonzero(abs(v - f(v)) <= 1e-11).tolist() for f in (np.min, np.max)]
    return np.asarray(values), {"worst_activation_degrees": [d["activation_gamma_degrees"] for d in (width, length, coverage)],
                                "span_support_vertex_ids": endpoints}


def kkt_fit(gradient, jacobian, x_scale, row_scale, objective_scale):
    """Solve scaled least squares then recover multipliers in physical units."""
    scaled_j = jacobian * x_scale / row_scale[:, None]
    scaled_g = gradient * x_scale / objective_scale
    singular = np.linalg.svd(scaled_j, compute_uv=False)
    lam, _, rank, _ = np.linalg.lstsq(scaled_j.T, scaled_g, rcond=None)
    physical = lam * objective_scale / row_scale
    residual = gradient - jacobian.T @ physical
    return {"rank": int(rank), "scaled_singular_values": singular.tolist(),
            "scaled_condition_2": float(singular[0] / singular[-1]) if singular[-1] else None,
            "multipliers": physical.tolist(), "all_multipliers_nonnegative": bool(np.min(physical) >= 0),
            "stationarity_residual": residual.tolist(),
            "scaled_stationarity_residual_norm": float(np.linalg.norm(residual*x_scale/objective_scale)),
            "scaled_jacobian": scaled_j.tolist()}


def derivative_study(x):
    cfg = span_search().config
    guarded = evaluate_design(x, span_search().guarded)
    corner_keys = [k for k, v in guarded["normalized_constraints"].items()
                   if "_corner_" in k and k.endswith("_upper") and abs(v) <= cfg.feasibility_tolerance]
    if not corner_keys:
        raise ValueError("Saved design has no active upper corner incidences")
    base, base_metadata = physical_metrics(x, cfg, corner_keys)
    x_scale = np.ptp(np.array(cfg.bounds), axis=1)
    rows = np.array([44.25, 30., 38., 80.])
    records = []
    for step in STEPS:
        plus, minus, metadata = [], [], []
        for col, d in enumerate(np.eye(len(x)) * step):
            up, up_events = physical_metrics(x + d, cfg, corner_keys)
            down, down_events = physical_metrics(x - d, cfg, corner_keys)
            plus.append(up)
            minus.append(down)
            metadata.append({"coordinate": DESIGN_NAMES[col], "plus": up_events, "minus": down_events})
        fwd = (np.array(plus).T - base[:, None]) / step
        back = (base[:, None] - np.array(minus).T) / step
        central = (fwd + back) / 2
        # Require equivalence at all steps and for both one-sided stencils.
        deviations = max(float(np.max(abs(matrix[4:] - matrix[4]) * x_scale / 80))
                         for matrix in (central, fwd, back))
        records.append({"step": step, "central": central.tolist(), "forward": fwd.tolist(), "backward": back.tolist(),
                        "max_scaled_corner_row_deviation": deviations, "probe_geometry": metadata})
    equivalent = all(r["max_scaled_corner_row_deviation"] <= CORNER_GRADIENT_TOL for r in records)
    scales = rows if equivalent else np.r_[rows[:3], np.full(len(corner_keys), rows[3])]
    for r in records:
        r["fits"] = {}
        for stencil in ("central", "forward", "backward"):
            derivative = np.array(r[stencil])
            jacobian = (np.vstack((derivative[1:4], derivative[4:].mean(axis=0)))
                        if equivalent else derivative[1:])
            r["fits"][stencil] = {**kkt_fit(derivative[0], jacobian, x_scale, scales, base[0]),
                                   "physical_jacobian": jacobian.tolist()}
    return {"design_coordinate_order": DESIGN_NAMES, "coordinate_scales": x_scale.tolist(),
            "active_row_order": ACTIVE_NAMES if equivalent else (*ACTIVE_NAMES[:3], *corner_keys),
            "active_row_scales": scales.tolist(), "objective_scale_cm2": base[0],
            "base_measurements": base.tolist(), "base_geometry": base_metadata, "corner_keys": corner_keys,
            "corner_equivalence_tolerance": CORNER_GRADIENT_TOL, "equivalent_corner_gradients": equivalent,
            "step_results": records, "prediction_step_index": 1}


def reoptimize(label, width_mm, length_mm, starts):
    search = span_search(width_mm, length_mm)
    runs, shared, finalists = [], {}, []
    for i, (source, x) in enumerate(starts):
        limit = (GEOMETRY_BUDGET - len(shared)) // (len(starts) - i)
        r = search.solve({"x": x, "source": source}, None, evaluation_budget=limit, shared_evaluations=shared)
        pool = [(row["material_area"], parameters_vector(row["parameters"]), {"type": "archive", "start_id": r["start_id"]})
                for row in r["feasible_trace"]]
        # Keep a physically eligible warm start between the solve guard and
        # the original requirements as a candidate for independent checking.
        seed = evaluate_design(x, search.config)
        core = [v for k, v in seed.get("constraint_margins", {}).items() if not k.startswith("panel_")]
        if seed["numerically_feasible"] and min(core) >= 0:
            pool.append((seed["measurements"]["material_area"], x, {"type": "seed", "start_id": r["start_id"]}))
        w, attempts = search.rank_pool(pool)
        if w:
            w = measured_design(search, search.checks[parameters_vector(w["parameters"])], w)
            finalists.append(w)
        runs.append({k: v for k, v in r.items() if k != "feasible_trace"} |
                    {"verified_finalist": w, "verification_attempts": attempts, "geometry_budget": limit})
    winner = min(finalists, key=lambda w: w["material_area"], default=None)
    spread = 100 * (max(w["material_area"] for w in finalists) - min(w["material_area"] for w in finalists)) if finalists else None
    print(f"{label}: {100*winner['material_area']:.8f} cm²; within-case spread {spread:.6g} cm²" if winner else f"{label}: unresolved", flush=True)
    return {"label": label, "width_change_mm": width_mm, "length_change_mm": length_mm, "winner": winner,
            "verified_starts": len(finalists), "verified_material_spread_cm2": spread,
            "runs": runs, "verification_checks": list(search.checks.values()), "new_geometry_evaluations": len(shared),
            "original_configuration": search.config.to_dict(), "guarded_configuration": search.guarded.to_dict()}


def compare_changes(baseline, locality, reopts, held_out):
    estimate = locality["step_results"][locality["prediction_step_index"]]
    fit = estimate["fits"]["central"]
    jacobian = np.array(fit["physical_jacobian"])
    gradient = np.array(estimate["central"][0])
    central_material = baseline["material_area"]
    x0 = parameters_vector(baseline["parameters"])
    base_spread = next(r["verified_material_spread_cm2"] for r in reopts if r["label"] == "unchanged") or 0.
    control_delta = next((100*abs(r["winner"]["material_area"] - central_material) for r in reopts
                          if r["label"] == "unchanged" and r["winner"]), 0.)
    # A conservative observed-variation yardstick, covering both endpoints
    # of a span comparison. Use the largest span spread for the held-out pair.
    typical_shift_spread = max((r["verified_material_spread_cm2"] or 0. for r in reopts), default=0.)
    cases = [(r["label"], r["width_change_mm"], r["length_change_mm"], 0., r["winner"],
              r["verified_material_spread_cm2"] or 0.) for r in reopts if r["label"] != "unchanged"]
    cases.extend((f"coverage_{100*r['coverage']:.2f}_percent", 0, 0, 100*(r["coverage"]-COVERAGE),
                  r["winner"], typical_shift_spread) for r in held_out)
    out = []
    for label, w_mm, l_mm, cov_pp, winner, spread in cases:
        rhs = np.r_[np.array([w_mm/10, l_mm/10, cov_pp]) * (1 + RELATIVE_GUARD), np.zeros(len(jacobian)-3)]
        dx_pred, *_ = np.linalg.lstsq(jacobian, rhs, rcond=None)
        prediction = float(np.dot(fit["multipliers"], rhs))
        actual = 100*(winner["material_area"]-central_material) if winner else None
        error = actual - prediction if actual is not None else None
        noise = base_spread + control_delta + spread
        dx_actual = np.subtract(parameters_vector(winner["parameters"]), x0) if winner else None
        out.append({"label": label, "width_change_mm": w_mm, "length_change_mm": l_mm, "coverage_change_pp": cov_pp,
                    "prediction_cm2": prediction, "measured_cm2": actual, "signed_error_cm2": error,
                    "repeatability_yardstick_cm2": noise,
                    "error_exceeds_repeatability": abs(error) > noise if error is not None else None,
                    "predicted_parameter_change": dx_pred.tolist(),
                    "actual_parameter_change": dx_actual.tolist() if winner else None,
                    "first_order_material_contributions_at_actual_change_cm2": (gradient * dx_actual).tolist()
                    if winner else None, "winner": winner})
    return out


def run_study(workers):
    started = time.perf_counter()
    winners, alternate, source = load_source()
    x0 = parameters_vector(winners[COVERAGE]["parameters"])
    starts = [("saved_38_percent", x0),
              ("saved_37_95_percent", parameters_vector(winners[.3795]["parameters"])),
              ("saved_38_05_percent", parameters_vector(winners[.3805]["parameters"])),
              ("saved_1086_875_compact", parameters_vector(alternate["parameters"]))]
    with ProcessPoolExecutor(max_workers=workers) as executor:
        replays = [executor.submit(rebuild_saved, target, winners[target]) for target in SOURCE_TARGETS]
        derivative = executor.submit(derivative_study, np.array(x0))
        scenario_jobs = [executor.submit(reoptimize, label, w, l, starts) for label, w, l in
                         (("unchanged", 0, 0), ("width_minus_1_mm", -1, 0), ("width_plus_1_mm", 1, 0),
                          ("length_minus_1_mm", 0, -1), ("length_plus_1_mm", 0, 1))]
        prior = [j.result() for j in replays]
        local = derivative.result()
        reopts = [job.result() for job in scenario_jobs]
    if not prior[1]["winner"]:
        raise ValueError("The saved central design did not pass independent verification")
    return {"source": source, "baseline_rebuild": prior[1], "held_out_rebuilds": [prior[0], prior[2]],
            "derivatives": local, "reoptimization": reopts,
            "comparisons": compare_changes(prior[1]["winner"], local, reopts, [prior[0], prior[2]]),
            "geometry_evaluation_budget_per_scenario": GEOMETRY_BUDGET, "elapsed_seconds": time.perf_counter() - started}


def main():

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    protect_inputs(args.output_dir, ("report.json", "reproduce.txt", "results.csv", "shadow_prices.csv",
                                    "predicted_vs_measured.png"), (REPOSITORY_ROOT / SOURCE,))
    from .constraint_sensitivity_outputs import save_outputs
    report = run_study(args.workers)
    save_outputs(report, args.output_dir)
    print(f"Saved sensitivity study to {args.output_dir.resolve()}", flush=True)


if __name__ == "__main__":
    main()
