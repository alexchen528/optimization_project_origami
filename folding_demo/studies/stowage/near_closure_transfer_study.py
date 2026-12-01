"""Predict and replay near closure for the saved 4x4 layout coverage winners."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform

import numpy as np
import scipy

from folding_demo.adapter import MiuraDemo, UPSTREAM_COMMIT
from folding_demo.evaluate import parameters_vector
from folding_demo.geometry import TOLERANCE, check_geometry
from folding_demo.near_closure_creases import (
    flat_multiplier_graph, interior_creases, predict_rotations, propagate_multipliers,
)
from .near_closure_study import (
    ANGLE_TOL, CM, GAMMAS, HEIGHT_LIMIT, REPLAY_FILES, ROOT_TOL_DEG, SOURCE_COMMIT, VERTEX_TOL_CM,
    fit_last_degree, load_saved_designs, replay, tied_creases, write_csv,
)
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs

LAYOUT = (4, 4)
OUTPUT = Path("outputs/near_closure_transfer_study")
HELD_OUT_DEGREES = (178., 177.)
FIT_GAMMAS = GAMMAS[(179 <= GAMMAS) & (GAMMAS < 180)]
COMMAND = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
           "-n origami python -m folding_demo.near_closure_transfer_study")


def predict_design(family, parameters):
    """Use flat sectors for the hinge prediction and only last-degree folds for height."""
    model = MiuraDemo(*parameters_vector(parameters), panel_rows=LAYOUT[0], panel_columns=LAYOUT[1])
    creases = interior_creases(model.faces)
    graph, input_id, _ = flat_multiplier_graph(model.flat_vertices, creases, *LAYOUT)
    k, path_checks = propagate_multipliers(graph, input_id)
    training = []
    for g in FIT_GAMMAS:
        v = model.fold(np.deg2rad(g))
        check_geometry(model.flat_vertices, v, model.faces)
        training.append({"gamma_deg": g, "height_cm": np.ptp(v[:, 2]) * CM})
    folded = model.fold(np.pi)
    check_geometry(model.flat_vertices, folded, model.faces)
    if np.max(abs(folded[:, 2])) > TOLERANCE:
        raise ValueError("The exact folded endpoint does not justify a zero height intercept")
    h1, training_error, count = fit_last_degree(training, "height_cm", 1, 0.)
    rows = []
    for g in HELD_OUT_DEGREES:
        _, residual = predict_rotations(np.deg2rad(g), k)
        rows.append({
            "family": family, "gamma_deg": g, "source_revision": SOURCE_COMMIT,
            "input_crease_id": creases[input_id].id, "training_count": count,
            "training_first_gamma_deg": FIT_GAMMAS[0], "training_last_gamma_deg": FIT_GAMMAS[-1],
            "height_intercept_cm": 0.0, "h1_cm_per_deg": h1, "max_training_height_error_cm": training_error,
            "min_absolute_flat_multiplier": min(abs(k)),
            "max_multiplier_path_relative_error": max(e[0] for e in path_checks),
            "predicted_crease_ids": " ".join(tied_creases(residual, creases)),
            "predicted_max_residual_deg": np.rad2deg(max(residual)), "predicted_height_cm": h1 * (180 - g),
        })
    return rows


def comparisons(runs, predictions):
    rows = []
    by_case = {(p["family"], float(p["gamma_deg"])): p for p in predictions}
    for diagnostics, measurements, crease_rows, *_ in runs:
        summary = diagnostics["summary"]
        family = summary["family"]
        if max(abs(summary[k]) for k in ("footprint_replay_difference_cm2", "material_replay_difference_cm2")) > 1e-9:
            raise ValueError(f"{family} endpoint or material did not reproduce the saved design")
        for g in HELD_OUT_DEGREES:
            p = by_case[family, g]
            state, = [r for r in measurements if r["gamma_deg"] == g]
            input_hinge, = [r for r in crease_rows if r["gamma_deg"] == g and r["engine_input"]]
            if p["input_crease_id"] != input_hinge["crease_id"]:
                raise ValueError("Input crease ID differs between prediction and replay")
            support = [r["vertices"] for r in diagnostics["z_support_changes_over_sweep"]
                       if r["first_sample_deg"] <= g][-1]
            height_error = float(p["predicted_height_cm"]) - state["height_cm"]
            residual_error = float(p["predicted_max_residual_deg"]) - state["max_crease_residual_deg"]
            rows.append({
                "family": family, "gamma_deg": g, "source_revision": p["source_revision"],
                **{k: summary[k] for k in ("a_units", "b_units", "alpha_rad", "delta_rad",
                                           "material_cm2", "folded_footprint_cm2")},
                "predicted_crease_ids": p["predicted_crease_ids"],
                "measured_crease_ids": state["least_closed_crease_ids"],
                "lag_set_agrees": p["predicted_crease_ids"] == state["least_closed_crease_ids"],
                "predicted_max_residual_deg": float(p["predicted_max_residual_deg"]),
                "measured_max_residual_deg": state["max_crease_residual_deg"],
                "residual_error_deg": residual_error,
                "predicted_height_cm": float(p["predicted_height_cm"]), "measured_height_cm": state["height_cm"],
                "height_error_cm": height_error, "relative_height_error_percent": 100 * height_error / state["height_cm"],
                "z_min_cm": state["z_min_cm"], "z_max_cm": state["z_max_cm"],
                "z_min_vertex_ids": " ".join(map(str, support["z_min"])),
                "z_max_vertex_ids": " ".join(map(str, support["z_max"])),
                "input_crease_id": input_hinge["crease_id"], "measured_signed_input_fold_deg": input_hinge["fold_deg"],
                **{k: summary[k] for k in ("height_crossings_deg", "worst_height_177_to_180_cm",
                                           "worst_height_gamma_deg", "height_margin_177_to_180_cm")},
            })
    return rows


def run(output):
    saved, source, hashes = load_saved_designs(LAYOUT)
    protect_inputs(output, (*REPLAY_FILES, "predictions.csv"), tuple(REPOSITORY_ROOT / path for path in hashes))
    output.mkdir(exist_ok=True, parents=True)
    predictions_path = output / "predictions.csv"
    write_csv(predictions_path, [prediction for row, winner in saved
                                for prediction in predict_design(row["family"], winner["parameters"])])
    prediction_hash = hashlib.sha256(predictions_path.read_bytes()).hexdigest()
    with predictions_path.open(newline="") as handle:
        predictions = list(csv.DictReader(handle))
    print(f"Saved held-out predictions to {predictions_path} before the full replay", flush=True)

    runs = [replay(row, winner, source, layout=LAYOUT) for row, winner in saved]
    results = comparisons(runs, predictions)
    write_csv(output / "summary.csv", results)
    write_csv(output / "activation_measurements.csv", [row for r in runs for row in r[1]])
    write_csv(output / "crease_measurements.csv", [row for r in runs for row in r[2]])
    (output / "reproduce.txt").write_text(COMMAND + "\n")

    from .near_closure_plots import plot_creases, plot_height
    plot_height(runs, output / "height_vs_activation.png")
    plot_creases(runs, output / "flat_crease_map.png", CM)
    report = {
        "layout": LAYOUT, "source_revision": SOURCE_COMMIT, "source_sha256": hashes,
        "predictions_sha256_before_replay": prediction_hash, "held_out_gamma_degrees": HELD_OUT_DEGREES,
        "fit_gamma_degrees": FIT_GAMMAS.tolist(), "sweep_gamma_degrees": GAMMAS.tolist(),
        "height_allowance_cm": HEIGHT_LIMIT, "root_xtol_deg": ROOT_TOL_DEG,
        "geometry_tolerance": TOLERANCE, "crease_tie_tolerance_rad": ANGLE_TOL,
        "extremum_vertex_tolerance_cm": VERTEX_TOL_CM,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                     "upstream_commit": UPSTREAM_COMMIT},
        "results": results, "designs": [r[0] for r in runs],
    }
    (output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"Saved {len(GAMMAS)} replay states per family with comparison and figures to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    run(parser.parse_args().output_dir)


if __name__ == "__main__":
    main()
