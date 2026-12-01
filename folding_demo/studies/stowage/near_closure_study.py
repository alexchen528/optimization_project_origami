"""Replay the saved 4x6 designs and measure their approach to full closure."""

import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import platform
import subprocess

import numpy as np
import scipy
from scipy.optimize import brentq

from folding_demo.adapter import MiuraDemo, UPSTREAM_COMMIT
from folding_demo.checks import validate_demo
from folding_demo.config import UniformMiuraConfig
from folding_demo.geometry import TOLERANCE, check_geometry, flat_polygon_areas, material_area
from folding_demo.near_closure_creases import (
    flat_multiplier_graph, interior_creases, measure_rotations, predict_rotations,
    propagate_multipliers,
)
from folding_demo.projected_coverage import coverage_geometry, target_bounds
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs

SOURCE = Path("outputs/layout_coverage_study")
SOURCE_COMMIT = "72524b1c9930aeab80d8da2d3d6ada8ce98e63c0"
OUTPUT = Path("outputs/near_closure_study")
LAYOUT = (4, 6)
TASK = "minimize_footprint_at_38_percent"
CAP_CM2 = 1100.0
CM = UniformMiuraConfig().centimeters_per_unit
HEIGHT_LIMIT = 4.0
RESIDUAL_TARGET = 10.0
ANGLE_TOL = 1e-10  # radians, also used to identify tied creases
VERTEX_TOL_CM = 1e-8
ROOT_TOL_DEG = 1e-10
GAMMAS = np.unique(np.r_[np.arange(3400, 3601) / 20,
                         np.arange(17900, 18001) / 100,
                         np.arange(179990, 180001) / 1000])
MODEL_CHECK_DEGREES = (15., 45., 90., 135., 160.)
COMMAND = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
           "-n origami python -m folding_demo.near_closure_study")
REPLAY_FILES = ("report.json", "summary.csv", "activation_measurements.csv", "crease_measurements.csv",
                "height_vs_activation.png", "flat_crease_map.png", "reproduce.txt")


def load_saved_designs(layout=LAYOUT):
    hashes = {}

    def read(name):
        path = SOURCE / name
        raw = (REPOSITORY_ROOT / path).read_bytes()
        committed = subprocess.check_output(
            ["git", "show", f"{SOURCE_COMMIT}:{path.as_posix()}"], cwd=REPOSITORY_ROOT)
        if raw != committed:
            raise ValueError(f"{path} differs from the saved study revision")
        hashes[path.as_posix()] = hashlib.sha256(raw).hexdigest()
        return raw

    rows = list(csv.DictReader(io.StringIO(read("summary.csv").decode())))
    report = json.loads(read("report.json"))
    selected = []
    for family in ("uniform", "nonuniform"):
        row, = [r for r in rows if (int(r["panel_rows"]), int(r["panel_columns"])) == layout
                and r["family"] == family and float(r["sheet_cap_cm2"]) == CAP_CM2
                and r["task"] == TASK and r["status"] == "verified"]
        cell, = [c for c in report["grid"] if c["layout"] == list(layout)
                 and c["family"] == family and c["cap_cm2"] == CAP_CM2 and c["task"] == TASK]
        winner = cell["winner"]
        if not np.isclose(winner["folded_footprint"] * CM**2, float(row["folded_footprint_cm2"]),
                          rtol=0, atol=1e-10):
            raise ValueError("Saved CSV and report disagree on the selected winner")
        selected.append((row, winner))
    return selected, report, hashes


def measure_package(vertices):
    xyz = vertices * CM
    low, high = xyz.min(axis=0), xyz.max(axis=0)
    w, length, height = high - low
    support = {f"{axis}_{side}": np.flatnonzero(abs(xyz[:, i] - extrema[i]) <= VERTEX_TOL_CM).tolist()
               for i, axis in enumerate("xyz") for side, extrema in (("min", low), ("max", high))}
    return {"width_cm": w, "length_cm": length, "footprint_cm2": w * length,
            "height_cm": height, "z_min_cm": low[2], "z_max_cm": high[2]}, support


def tied_creases(residuals, creases):
    worst = max(residuals)
    return [c.id for r, c in zip(residuals, creases) if worst - r <= ANGLE_TOL]


def find_crossings(rows, target, field, measure):
    """Refine every sampled sign change and report the fit direction."""
    roots = []
    for lo, hi in zip(rows, rows[1:]):
        a, b = lo[field] - target, hi[field] - target
        if a * b < 0 or (a == 0) != (b == 0):
            bracket = [lo["gamma_deg"], hi["gamma_deg"]]
            gamma = brentq(lambda angle: measure(angle)[field] - target, *bracket, xtol=ROOT_TOL_DEG)
            if roots and abs(gamma - roots[-1]["state"]["gamma_deg"]) <= ROOT_TOL_DEG:
                if roots[-1]["direction"] != ("decreasing" if a > b else "increasing"):
                    roots[-1]["direction"] = "touch"
                continue
            roots.append({"bracket_deg": bracket, "state": measure(gamma),
                          "direction": "decreasing" if a > b else "increasing"})
    return roots


def fit_last_degree(rows, field, power, intercept):
    """Fixed-intercept least squares using only 179° <= gamma < 180°."""
    training = [r for r in rows if 179 <= r["gamma_deg"] < 180]
    shortfall = np.array([180 - r["gamma_deg"] for r in training])
    y = np.array([r[field] for r in training]) - intercept
    x = shortfall**power
    slope = np.dot(x, y) / np.dot(x, x)
    return slope, np.max(abs(y - slope * x)), len(training)


def support_changes(supports, axes, start=177):
    changes = []
    previous = None
    for g, support in supports.items():
        if not start <= g < 180:
            continue
        active = {k: v for k, v in support.items() if k[0] in axes}
        if active != previous:
            changes.append({"first_sample_deg": g, "vertices": active})
            previous = active
    return changes


def local_fits(rows, supports):
    endpoint = rows[-1]["footprint_cm2"]
    result = {"folded_area_intercept_cm2": endpoint}
    for field, power, intercept in (("height_cm", 1, 0.0), ("footprint_cm2", 2, endpoint)):
        slope, training_error, count = fit_last_degree(rows, field, power, intercept)
        result["fit_states"] = count
        checks = []
        for r in rows:
            g = r["gamma_deg"]
            if g in (177., 178.):
                prediction = intercept + slope * (180 - g)**power
                checks.append({"gamma_deg": g, "actual": r[field], "predicted": prediction,
                               "predicted_minus_measured": prediction - r[field]})
        result[field] = {"power": power, "coefficient_per_degree_to_power": slope,
                         "max_training_error": training_error, "held_out": checks}
    for axes in ("xy", "z"):
        result[f"{axes}_support_changes"] = support_changes(supports, axes)
    return result


def replay(row, winner, source, *, layout=LAYOUT):
    family = row["family"]
    parameters = {"delta_radians": 0.0, **winner["parameters"]}
    model = MiuraDemo(*(parameters[k] for k in ("a", "b", "alpha_radians", "delta_radians")),
                      panel_rows=layout[0], panel_columns=layout[1])
    geometry = validate_demo(model)
    creases = interior_creases(model.faces)
    graph, input_id, sector_error = flat_multiplier_graph(model.flat_vertices, creases, *layout)
    multipliers, path_errors = propagate_multipliers(graph, input_id)
    path_error, i, j, vertex = max(path_errors)
    _, nominal_residual = predict_rotations(np.pi / 2, multipliers)
    predicted_lag = tied_creases(nominal_residual, creases)
    measurements = []
    crease_rows = []
    prediction_checks = []
    supports = {}

    def measure(degrees, record=False):
        gamma = np.deg2rad(degrees)
        vertices = model.fold(gamma)
        check_geometry(model.flat_vertices, vertices, model.faces)
        dims, support = measure_package(vertices)
        fold, residual = measure_rotations(vertices, model.faces, creases)
        lag = tied_creases(residual, creases)
        state = {"family": family, "gamma_deg": float(degrees), **dims,
                 "height_margin_to_4_cm": HEIGHT_LIMIT - dims["height_cm"],
                 "max_crease_residual_deg": np.rad2deg(max(residual)),
                 "least_closed_crease_ids": " ".join(lag)}
        if record:
            pred_fold, pred_residual = predict_rotations(gamma, multipliers)
            if 0 < degrees < 180:
                fold_error = abs(fold - pred_fold)
                residual_error = abs(residual - pred_residual)
                worst = int(np.argmax(residual_error))
                prediction_checks.append({
                    "gamma_deg": degrees, "max_signed_fold_error_deg": np.rad2deg(max(fold_error)),
                    "max_crease_residual_error_deg": np.rad2deg(residual_error[worst]),
                    "worst_residual_crease_id": creases[worst].id,
                    "signed_input_error_deg": abs(np.rad2deg(fold[input_id]) + degrees),
                    "lag_set_agrees": lag == predicted_lag,
                })
            if degrees in GAMMAS:
                supports[degrees] = support
                for k, crease in enumerate(creases):
                    crease_rows.append({"family": family, "gamma_deg": float(degrees),
                                       "crease_id": crease.id, "vertex_start": crease.vertices[0],
                                       "vertex_end": crease.vertices[1], "right_panel": crease.right_face,
                                       "left_panel": crease.left_face, "engine_input": k == input_id,
                                       "fold_deg": np.rad2deg(fold[k]) if degrees < 180 else None,
                                       "remaining_deg": np.rad2deg(residual[k]),
                                       "least_closed": crease.id in lag,
                                       "flat_half_angle_multiplier_to_input": multipliers[k],
                                       "predicted_remaining_deg": np.rad2deg(pred_residual[k])})
        return state

    flat_state = measure(0.)
    _, flat_residual = measure_rotations(model.fold(0), model.faces, creases)
    _, folded_residual = measure_rotations(model.fold(np.pi), model.faces, creases)
    endpoint_errors = {"flat_max_error_from_pi_rad": max(np.pi - flat_residual),
                       "folded_max_error_from_zero_rad": max(folded_residual)}
    if max(endpoint_errors.values()) > ANGLE_TOL:
        raise ValueError("Crease rotation convention failed at the flat or folded endpoint")
    for g in (*MODEL_CHECK_DEGREES, *GAMMAS):
        state = measure(g, record=True)
        if g in GAMMAS:
            measurements.append(state)
    folded_state = measurements[-1]
    at_177 = next(r for r in measurements if r["gamma_deg"] == 177)
    height_crossings = find_crossings(measurements, HEIGHT_LIMIT, "height_cm", measure)
    residual_crossings = find_crossings(measurements, RESIDUAL_TARGET, "max_crease_residual_deg", measure)
    worst_fit = max((r for r in measurements if r["gamma_deg"] >= 177), key=lambda r: r["height_cm"])
    area = material_area(model.flat_vertices, model.faces) * CM**2
    area_check = sum(flat_polygon_areas(model.flat_vertices, model.faces)) * CM**2
    if abs(area - area_check) > TOLERANCE * area:
        raise ValueError("Material area disagrees with independent shoelace measurement")
    target_cm = source["target_size_cm"]
    bounds = target_bounds(model.fold(np.pi / 2), np.asarray(target_cm) / CM)
    deployment = [(float(g), model.fold(g)) for g in source["verification_activation_radians"]]
    g_worst, coverage = min(((g, coverage_geometry(v, model.faces, bounds)) for g, v in deployment),
                            key=lambda sample: sample[1])
    width, length = np.min([np.ptp(v[:, :2], axis=0) * CM for _, v in deployment], axis=0)
    footprint = folded_state["footprint_cm2"]
    model_errors = max(prediction_checks, key=lambda r: r["max_crease_residual_error_deg"])
    summary = {
        "family": family, "material_cap_cm2": CAP_CM2, "a_units": parameters["a"], "b_units": parameters["b"],
        "alpha_rad": parameters["alpha_radians"], "delta_rad": parameters["delta_radians"],
        "material_cm2": area, "material_replay_difference_cm2": area - CM**2 * winner["material_area"],
        "folded_footprint_cm2": footprint, "footprint_replay_difference_cm2": footprint - CM**2 * winner["folded_footprint"],
        "worst_deployed_width_cm": width, "worst_deployed_length_cm": length,
        "worst_sampled_coverage_percent": 100 * coverage, "worst_coverage_gamma_deg": np.rad2deg(g_worst),
        "coverage_replay_difference_pp": 100 * (coverage - winner["worst_coverage"]["value"]),
        "height_at_177_cm": at_177["height_cm"], "max_residual_at_177_deg": at_177["max_crease_residual_deg"],
        "worst_height_177_to_180_cm": worst_fit["height_cm"], "worst_height_gamma_deg": worst_fit["gamma_deg"],
        "height_margin_177_to_180_cm": worst_fit["height_margin_to_4_cm"],
        "height_crossings_deg": " ".join(str(c["state"]["gamma_deg"]) for c in height_crossings),
        "matched_10_deg_gamma": " ".join(str(c["state"]["gamma_deg"]) for c in residual_crossings),
        "matched_10_deg_height_cm": " ".join(str(c["state"]["height_cm"]) for c in residual_crossings),
        "input_crease_id": creases[input_id].id, "least_closed_crease_ids_at_177": at_177["least_closed_crease_ids"],
        "max_prediction_residual_error_deg": model_errors["max_crease_residual_error_deg"],
    }
    diagnostics = {
        "summary": summary, "source_csv_row": row, "parameters": parameters,
        "geometry": geometry, "source_collision_status": winner["collision_status"],
        "crease_endpoint_errors": endpoint_errors,
        "flat_state": flat_state, "folded_state": folded_state, "state_at_177": at_177,
        "height_crossings": height_crossings, "max_crease_residual_crossings": residual_crossings,
        "fit_177_to_180": worst_fit, "local_fits": local_fits(measurements, supports),
        "z_support_changes_over_sweep": support_changes(supports, "z", start=GAMMAS[0]),
        "height_increases_over_sweep": int(np.count_nonzero(np.diff([r["height_cm"] for r in measurements]) > 0)),
        "prediction": {
            "max_sector_supplement_error_rad": sector_error,
            "max_relative_path_error": path_error, "worst_path_edge": [creases[i].id, creases[j].id],
            "worst_path_vertex": vertex, "path_edge_checks": len(path_errors),
            "path_edges_exceeding_tolerance": sum(e[0] > TOLERANCE for e in path_errors),
            "max_signed_fold_error_deg": max(r["max_signed_fold_error_deg"] for r in prediction_checks),
            "max_signed_input_error_deg": max(r["signed_input_error_deg"] for r in prediction_checks),
            "worst_prediction": model_errors,
            "measured_states_checked": len(prediction_checks),
            "lag_set_disagreements_deg": [r["gamma_deg"] for r in prediction_checks if not r["lag_set_agrees"]],
            "flat_predicted_lag_ids": predicted_lag,
            "absolute_multipliers_rounded_to_12_decimals": dict(Counter(np.round(abs(multipliers), 12))),
            "representative_checks": [r for r in prediction_checks if r["gamma_deg"] in (*MODEL_CHECK_DEGREES, 170, 177, 179)],
        },
    }
    return diagnostics, measurements, crease_rows, model, creases


def write_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    output = parser.parse_args().output_dir
    saved, source, hashes = load_saved_designs()
    protect_inputs(output, REPLAY_FILES, tuple(REPOSITORY_ROOT / path for path in hashes))
    runs = [replay(row, winner, source) for row, winner in saved]
    output.mkdir(exist_ok=True, parents=True)
    write_csv(output / "summary.csv", [r[0]["summary"] for r in runs])
    write_csv(output / "activation_measurements.csv", [row for r in runs for row in r[1]])
    write_csv(output / "crease_measurements.csv", [row for r in runs for row in r[2]])
    (output / "reproduce.txt").write_text(COMMAND + "\n")

    from .near_closure_plots import plot_creases, plot_height
    plot_height(runs, output / "height_vs_activation.png")
    plot_creases(runs, output / "flat_crease_map.png", CM)
    report = {
        "source_revision": SOURCE_COMMIT, "source_sha256": hashes,
        "deployment_requirements": {
            "minimum_spans_cm": source["target_size_cm"], "target_size_cm": source["target_size_cm"],
            "minimum_coverage_fraction": source["target_coverage"], "activation_samples": len(source["verification_activation_radians"]),
            "activation_interval_rad": [source["verification_activation_radians"][i] for i in (0, -1)],
        },
        "sweep_gamma_degrees": GAMMAS.tolist(), "root_xtol_deg": ROOT_TOL_DEG,
        "allowance_cm": HEIGHT_LIMIT, "matched_residual_deg": RESIDUAL_TARGET,
        "geometry_tolerance": TOLERANCE, "crease_tie_tolerance_rad": ANGLE_TOL,
        "extremum_vertex_tolerance_cm": VERTEX_TOL_CM,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                     "upstream_commit": UPSTREAM_COMMIT},
        "designs": [r[0] for r in runs],
    }
    (output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"Saved {len(GAMMAS)} near-closure states per design and figures to {output}")


if __name__ == "__main__":
    main()
