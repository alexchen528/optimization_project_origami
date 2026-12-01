"""Compare equal local-angle allowances at the interior hinges of saved designs."""

import argparse
from functools import cache
import hashlib
import json
from pathlib import Path
import platform
import subprocess

import numpy as np
import scipy
from scipy.optimize import brentq

from folding_demo.adapter import MiuraDemo, UPSTREAM_COMMIT
from folding_demo.checks import validate_demo
from folding_demo.evaluate import parameters_vector
from folding_demo.geometry import TOLERANCE, check_geometry, flat_polygon_areas, material_area
from folding_demo.near_closure_creases import (
    flat_multiplier_graph, interior_creases, measure_rotations, predict_rotations, propagate_multipliers,
)
from .near_closure_study import (
    ANGLE_TOL, CM, GAMMAS, HEIGHT_LIMIT, ROOT_TOL_DEG, SOURCE_COMMIT,
    find_crossings, load_saved_designs, measure_package, write_csv,
)
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs

OUTPUT = Path("outputs/crease_control_study")
REDESIGN = Path("outputs/enclosure_redesign_study/verification.json")
REDESIGN_REVISION = "905dc07b730c4c19f1f69e6b0df6de7743241fba"
LOCAL_DEGREES = np.arange(301) / 100
MULTIPLIER_RTOL = 1e-10
ROOT_TOL_RAD = np.deg2rad(ROOT_TOL_DEG)
COMMAND = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
           "-n origami python -m folding_demo.crease_control_study")
LABELS = {
    "uniform_4x6": "4×6 uniform",
    "compact_4x6": "4×6 original adjustment",
    "redesign_4x6": "4×6 enclosure redesign",
    "compact_4x4": "4×4 original adjustment",
}


def load_designs():
    saved_4x6, _, hashes = load_saved_designs((4, 6))
    saved_4x4, _, _ = load_saved_designs((4, 4))
    raw = (REPOSITORY_ROOT / REDESIGN).read_bytes()
    if raw != subprocess.check_output(["git", "show", f"{REDESIGN_REVISION}:{REDESIGN}"], cwd=REPOSITORY_ROOT):
        raise ValueError("The enclosure redesign report differs from its saved revision")
    hashes[str(REDESIGN)] = hashlib.sha256(raw).hexdigest()
    report = json.loads(raw)
    checked = report["winners"]["nonuniform"]
    if not checked["passed"]:
        raise ValueError("Expected a verified adjustable enclosure winner")
    evaluation = checked["layout_verification"]["original_evaluation"]
    redesign = {"parameters": evaluation["parameters"],
                "folded_footprint": evaluation["measurements"]["folded"]["projected_rectangle_area"],
                "material_area": evaluation["measurements"]["material_area"]}
    designs = [
        ("uniform_4x6", (4, 6), saved_4x6[0][1], SOURCE_COMMIT),
        ("compact_4x6", (4, 6), saved_4x6[1][1], SOURCE_COMMIT),
        ("redesign_4x6", (4, 6), redesign, REDESIGN_REVISION),
        ("compact_4x4", (4, 4), saved_4x4[1][1], SOURCE_COMMIT),
    ]
    return designs, hashes


def input_shortfall(local_shortfall, k):
    """Map an unsigned hinge residual in radians to original-input shortfall."""
    return 2 * np.arctan(abs(k) * np.tan(local_shortfall / 2))


def multiplier_groups(k):
    """Group signed multipliers by their magnitudes, smallest magnitude first."""
    groups = []
    for i in np.argsort(abs(k), kind="stable"):
        if not groups or not np.isclose(abs(k[i]), abs(k[groups[-1][0]]), rtol=MULTIPLIER_RTOL, atol=0):
            groups.append([])
        groups[-1].append(int(i))
    return [sorted(indices) for indices in groups]


def grid_position(vertex, layout):
    return divmod(vertex, layout[1] + 1)


def on_boundary(vertex, layout):
    row, col = grid_position(vertex, layout)
    return row in (0, layout[0]) or col in (0, layout[1])


def measured_input_angle(local, gammas, residual_grid, residual_at):
    """Independently bracket and invert a decreasing measured crease residual."""
    if local == 0 and abs(residual_grid[-1]) <= ANGLE_TOL:
        return gammas[-1]
    i = int(np.searchsorted(-residual_grid, -local))
    if not 0 < i < len(gammas):
        raise ValueError("Local shortfall is outside the measured root brackets")
    return brentq(lambda gamma: residual_at(gamma) - local, gammas[i - 1], gammas[i], xtol=ROOT_TOL_RAD)


def replay_design(design, layout, saved, revision):
    model = MiuraDemo(*parameters_vector(saved["parameters"]), panel_rows=layout[0], panel_columns=layout[1])
    geometry = validate_demo(model)
    creases = interior_creases(model.faces)
    graph, input_id, sector_error = flat_multiplier_graph(model.flat_vertices, creases, *layout)
    k, path_checks = propagate_multipliers(graph, input_id)
    boundary = [tuple(v for v in c.vertices if on_boundary(v, layout)) for c in creases]

    @cache
    def observe(gamma):
        vertices = model.fold(gamma)
        check_geometry(model.flat_vertices, vertices, model.faces)
        dimensions, _ = measure_package(vertices)
        signed, remaining = measure_rotations(vertices, model.faces, creases)
        return dimensions, signed, remaining

    gammas = np.deg2rad(GAMMAS)
    measured = np.array([observe(g)[2] for g in gammas])
    decreases = -np.diff(measured, axis=0)
    if np.any(decreases <= 0):
        raise ValueError(f"{design}: a measured crease residual was not strictly decreasing")
    input_angle_error = max(abs(observe(g)[1][input_id] + g) for g in gammas[:-1])
    if input_angle_error > ANGLE_TOL:
        raise ValueError(f"{design}: signed engine input crease disagrees with -gamma")

    def height_state(degrees):
        return {"gamma_deg": degrees, **observe(np.deg2rad(degrees))[0]}

    height_grid = [height_state(g) for g in GAMMAS]
    roots = find_crossings(height_grid, HEIGHT_LIMIT, "height_cm", height_state)
    crossing = next((r["state"]["gamma_deg"] for r in reversed(roots)
                     if r["direction"] == "decreasing"), None)
    crossing_remaining = (observe(np.deg2rad(crossing))[2] if crossing is not None else [None] * len(creases))
    predicted_crossing = (predict_rotations(np.deg2rad(crossing), k)[1] if crossing is not None
                          else [None] * len(creases))
    endpoint = height_grid[-1]["footprint_cm2"]
    area = material_area(model.flat_vertices, model.faces)
    if abs(area - sum(flat_polygon_areas(model.flat_vertices, model.faces))) > area * TOLERANCE:
        raise ValueError(f"{design}: sheet area disagrees with the shoelace check")
    if not np.allclose([endpoint, CM**2 * area], CM**2 * np.array([saved["folded_footprint"], saved["material_area"]]),
                       atol=1e-9, rtol=0):
        raise ValueError(f"{design}: parameters did not reproduce the saved areas")

    groups, samples, hinge_rows = [], [], []

    def invert(target, i):
        return measured_input_angle(target, gammas, measured[:, i], lambda g: observe(g)[2][i])

    for group_id, indices in enumerate(multiplier_groups(k), 1):
        representative = input_id if input_id in indices else indices[0]
        interior_ids = [creases[i].id for i in indices if not boundary[i]]
        boundary_ids = [creases[i].id for i in indices if boundary[i]]
        group_samples = []
        for degrees, local in zip(LOCAL_DEGREES, np.deg2rad(LOCAL_DEGREES)):
            s = input_shortfall(local, k[representative])
            gamma = np.pi - s
            dims, _, remaining = observe(gamma)
            inverted = invert(local, representative)
            group_samples.append({
                "design": design, "group": group_id, "local_shortfall_deg": degrees,
                "mapped_input_shortfall_deg": np.rad2deg(s),
                "mapped_input_gamma_deg": np.rad2deg(gamma), "measured_root_input_gamma_deg": np.rad2deg(inverted),
                "root_minus_mapped_deg": np.rad2deg(inverted - gamma),
                "max_measured_residual_error_deg": np.rad2deg(max(abs(remaining[indices] - local))),
                **dims, "height_margin_cm": HEIGHT_LIMIT - dims["height_cm"],
            })
        samples.extend(group_samples)
        worst = max(group_samples, key=lambda state: state["height_cm"])
        group = {
            "design": design, "group": group_id, "abs_k": abs(k[representative]),
            "representative_crease": creases[representative].id,
            "crease_ids": " ".join(creases[i].id for i in indices),
            "fully_interior_crease_ids": " ".join(interior_ids),
            "boundary_ended_crease_ids": " ".join(boundary_ids),
            "contains_original_input": input_id in indices,
            "worst_local_shortfall_deg": worst["local_shortfall_deg"],
            "input_shortfall_at_worst_deg": worst["mapped_input_shortfall_deg"],
            "input_gamma_at_worst_deg": worst["mapped_input_gamma_deg"],
            "root_input_gamma_at_worst_deg": worst["measured_root_input_gamma_deg"],
            "worst_height_cm": worst["height_cm"], "height_margin_cm": worst["height_margin_cm"],
            "width_at_worst_cm": worst["width_cm"], "length_at_worst_cm": worst["length_cm"],
            "height_crossing_input_gamma_deg": crossing,
            "local_shortfall_at_4_cm_deg": np.rad2deg(crossing_remaining[representative]) if crossing is not None else None,
            "predicted_local_shortfall_at_4_cm_deg": np.rad2deg(predicted_crossing[representative]) if crossing is not None else None,
            "endpoint_footprint_cm2": endpoint,
            "max_angle_inversion_error_deg": max(abs(r["root_minus_mapped_deg"]) for r in group_samples),
            "max_measured_residual_error_deg": max(r["max_measured_residual_error_deg"] for r in group_samples),
        }
        if max(group["max_angle_inversion_error_deg"], group["max_measured_residual_error_deg"]) > np.rad2deg(ANGLE_TOL):
            raise ValueError(f"{design}: inconsistent mapped and measured crease angles in group {group_id}")
        groups.append(group)
        for i in indices:
            hinge = creases[i]
            local = np.deg2rad(LOCAL_DEGREES[-1])
            gamma = np.pi - input_shortfall(local, k[i])
            inverted = invert(local, i)
            if abs(inverted - gamma) > ANGLE_TOL:
                raise ValueError(f"{design}: mapped and inverted input angles disagree at crease {hinge.id}")
            r0, c0 = grid_position(hinge.vertices[0], layout)
            r1, c1 = grid_position(hinge.vertices[1], layout)
            hinge_rows.append({
                "design": design, "group": group_id, "crease_id": hinge.id, "signed_k": k[i], "abs_k": abs(k[i]),
                "vertex_start_row": r0, "vertex_start_column": c0, "vertex_end_row": r1, "vertex_end_column": c1,
                "right_panel": hinge.right_face, "left_panel": hinge.left_face, "original_input": i == input_id,
                "boundary_ended": bool(boundary[i]), "boundary_endpoint_ids": " ".join(map(str, boundary[i])),
                "mapped_input_gamma_at_3_deg": np.rad2deg(gamma),
                "root_input_gamma_at_3_deg": np.rad2deg(inverted), "root_minus_mapped_at_3_deg": np.rad2deg(inverted - gamma),
                "local_shortfall_at_4_cm_deg": np.rad2deg(crossing_remaining[i]) if crossing is not None else None,
            })

    def best_eligible(ids_key):
        return min((g for g in groups if g[ids_key]), key=lambda g: (g["worst_height_cm"], g["abs_k"]))

    original = next(g for g in groups if g["contains_original_input"])
    interior = best_eligible("fully_interior_crease_ids")
    boundary_ended = best_eligible("boundary_ended_crease_ids")
    selected = [
        {"choice": choice, "selected_crease_ids": ids, **group}
        for choice, ids, group in (
            ("original_input", creases[input_id].id, original),
            ("best_fully_interior", interior["fully_interior_crease_ids"], interior),
            ("best_boundary_ended", boundary_ended["boundary_ended_crease_ids"], boundary_ended),
        )
    ]
    diagnostics = {
        "design": design, "layout": layout, "source_revision": revision, "parameters": saved["parameters"],
        "anchor_panel": (layout[0] - 1, layout[1] - 1), "endpoint_footprint_cm2": endpoint, "material_cm2": CM**2 * area,
        "geometry": geometry, "original_input_crease": creases[input_id].id,
        "max_signed_input_angle_error_deg": np.rad2deg(input_angle_error),
        "min_measured_residual_decrease_deg": np.rad2deg(decreases.min()),
        "max_flat_sector_error_rad": sector_error, "max_multiplier_path_relative_error": max(p[0] for p in path_checks),
        "height_increases_over_original_grid": int(np.count_nonzero(np.diff([r["height_cm"] for r in height_grid]) > 0)),
        "height_crossings": roots,
    }
    return selected, groups, hinge_rows, samples, diagnostics


def plot_height(selected, samples, output):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.5), sharex=True, sharey=True, layout="constrained")
    for ax, (design, title) in zip(axes.flat, LABELS.items()):
        ax.axhline(HEIGHT_LIMIT, color="#656a73", linestyle=":", linewidth=1.4)
        plotted = set()
        for row, color, style in zip((r for r in selected if r["design"] == design),
                                     ("#9c4026", "#18658a", "#4b8366"), ("-", "-", "--")):
            if row["group"] in plotted:
                continue
            plotted.add(row["group"])
            curve = [r for r in samples if r["design"] == design and r["group"] == row["group"]]
            ax.plot([s["local_shortfall_deg"] for s in curve], [s["height_cm"] for s in curve],
                    color=color, linestyle=style, lw=2.2)
            ax.annotate(f'{row["worst_height_cm"]:.2f}', (3, row["worst_height_cm"]), xytext=(-5, 4),
                        textcoords="offset points", ha="right", color=color, fontsize=9)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=11)
        ax.set(xlim=(0, 3.04), ylim=(0, 5.3), xticks=range(4))
        ax.grid(axis="y", alpha=.2)
    fig.supxlabel("Shortfall at the controlled crease (degrees)")
    fig.supylabel("Total package height (cm)")
    legend = [Line2D([0], [0], color=color, linestyle=style, lw=2, label=label)
              for color, style, label in (("#9c4026", "-", "Original input"),
                                           ("#18658a", "-", "Best fully interior and boundary-ended (tied)"),
                                           ("#656a73", ":", "4 cm allowance"))]
    fig.legend(handles=legend, loc="outside upper center", frameon=False, ncols=3)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def run(output):
    designs, hashes = load_designs()
    protect_inputs(output, ("summary.csv", "crease_groups.csv", "crease_measurements.csv", "angle_sweep.csv",
                            "reproduce.txt", "report.json", "height_vs_local_shortfall.png"),
                   tuple(REPOSITORY_ROOT / path for path in hashes))
    comparisons, groups, creases, samples, details = [], [], [], [], []
    for design in designs:
        selected, group_rows, hinge_rows, states, diagnostics = replay_design(*design)
        comparisons.extend(selected)
        groups.extend(group_rows)
        creases.extend(hinge_rows)
        samples.extend(states)
        details.append(diagnostics)
        print(f"{LABELS[design[0]]}: {len(hinge_rows)} creases, {len(group_rows)} multiplier groups", flush=True)
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "summary.csv", comparisons)
    write_csv(output / "crease_groups.csv", groups)
    write_csv(output / "crease_measurements.csv", creases)
    write_csv(output / "angle_sweep.csv", samples)
    (output / "reproduce.txt").write_text(COMMAND + "\n")
    report = {
        "source_sha256": hashes, "designs": details, "height_limit_cm": HEIGHT_LIMIT,
        "original_sweep_gamma_degrees": GAMMAS.tolist(), "controlled_shortfalls_degrees": LOCAL_DEGREES.tolist(),
        "multiplier_group_relative_tolerance": MULTIPLIER_RTOL, "geometry_tolerance": TOLERANCE,
        "endpoint_residual_tolerance_rad": ANGLE_TOL, "root_xtol_deg": ROOT_TOL_DEG,
        "max_group_root_error_deg": max(abs(r["root_minus_mapped_deg"]) for r in samples),
        "max_individual_root_error_at_3_deg": max(abs(r["root_minus_mapped_at_3_deg"]) for r in creases),
        "max_panel_normal_residual_error_deg": max(r["max_measured_residual_error_deg"] for r in samples),
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                     "upstream_commit": UPSTREAM_COMMIT},
    }
    (output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    plot_height(comparisons, samples, output / "height_vs_local_shortfall.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    run(parser.parse_args().output_dir)


if __name__ == "__main__":
    main()
