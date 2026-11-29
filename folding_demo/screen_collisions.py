"""Read-only post-optimization sampled self-collision diagnostic for saved designs."""

import argparse
from collections import Counter
import hashlib
from itertools import combinations
import json
from pathlib import Path
import platform
import time

import numpy as np

from .adapter import MiuraDemo, UPSTREAM_COMMIT
from .collisions import (
    COLLISION_TYPES, EVENT_TYPES, FLAGGED_TYPES, RELATIVE_TOLERANCE,
    ROUNDOFF_RELATIVE, SENSITIVITY_FACTOR, classify_panel_pair,
)
from .evaluate import parameters_vector
from .geometry import GeometryError, check_geometry, panel_corner_angles, projected_dimensions
from .output_paths import protect_inputs

GAMMAS = np.linspace(0, np.pi, 361)
RECHECK_OFFSET = (np.pi / 360) / 10


def _check_pair(vertices, faces, i, j, gamma, scale):
    try:
        return classify_panel_pair(vertices, faces[i], faces[j], gamma, scale)
    except GeometryError as error:
        return {"classification": "inconclusive", "reason": str(error)}


def screen_model(model, angles=GAMMAS, progress=None):
    """Check every pair, including neighbors; nearby probes never replace samples."""
    started = time.perf_counter()
    flat, faces = model.flat_vertices, model.faces
    check_geometry(flat, flat, faces)
    panel_corner_angles(flat, faces)  # Predicates require convex quadrilaterals.
    scale = float(np.linalg.norm(flat[:, None] - flat[None, :], axis=2).max())
    pairs = np.asarray(list(combinations(range(len(faces)), 2)), dtype=int).reshape(-1, 2)
    first, second = pairs.T
    columns = getattr(model, "panel_columns", len(faces))
    counts = Counter({name: 0 for name in EVENT_TYPES})
    events, states, failures = [], [], []
    recheck_cache, recheck_counts = {}, Counter()
    recheck_failures = []
    prescribed = {}

    def nearby(gamma, i, j):
        records = []
        for g in (gamma - RECHECK_OFFSET, gamma + RECHECK_OFFSET):
            if not 0 <= g <= np.pi:
                continue
            g = float(g)
            if g not in recheck_cache:
                try:
                    v = model.fold(g)
                    check_geometry(flat, v, faces)
                    recheck_cache[g] = v
                except GeometryError as error:
                    recheck_cache[g] = str(error)
                    recheck_failures.append({"gamma_radians": g, "reason": str(error)})
            cached = recheck_cache[g]
            result = ({"classification": "inconclusive", "reason": cached}
                      if isinstance(cached, str) else _check_pair(cached, faces, i, j, g, scale))
            recheck_counts[result["classification"]] += 1
            records.append({"gamma_radians": g, **result})
        return records

    for index, gamma in enumerate(angles):
        gamma = float(gamma)
        try:
            vertices = model.fold(gamma)
            residuals = check_geometry(flat, vertices, faces)
        except GeometryError as error:
            failure = {"sample_index": index, "gamma_radians": gamma, "reason": str(error)}
            failures.append(failure)
            states.append({**failure, "status": "fold_or_geometry_failure", "pairs_checked": 0})
            continue
        state_counts = Counter()
        # Apply the pair predicate's same loose bounding-box test in bulk.
        # Every bounding-box rejection still counts as a checked pair.
        panels = vertices[faces]
        low, high = panels.min(axis=1), panels.max(axis=1)
        gaps = np.maximum(low[first], low[second]) - np.minimum(high[first], high[second])
        separated = gaps.max(axis=1) > SENSITIVITY_FACTOR * RELATIVE_TOLERANCE * scale
        bbox_rejected = int(np.count_nonzero(separated))
        state_counts["disjoint"] = bbox_rejected
        counts["disjoint"] += bbox_rejected
        for i, j in pairs[~separated].tolist():
            result = _check_pair(vertices, faces, i, j, gamma, scale)
            classification = result["classification"]
            counts[classification] += 1
            state_counts[classification] += 1
            if classification in FLAGGED_TYPES:
                events.append({"sample_index": index, "gamma_radians": gamma,
                               "gamma_degrees": float(np.rad2deg(gamma)),
                               "panel_ids": [i, j],
                               "panel_row_column_zero_based": [list(divmod(i, columns)), list(divmod(j, columns))],
                               **result, "nearby_rechecks": nearby(gamma, i, j)})
        states.append({"sample_index": index, "gamma_radians": gamma,
                       "status": "inconclusive" if state_counts["inconclusive"] else "conclusive",
                       "pairs_checked": len(pairs), "counts_by_event_type": dict(state_counts),
                       "bounding_box_rejections": bbox_rejected, "geometry_residuals": residuals})
        if gamma in (np.pi / 2, np.pi):
            prescribed["deployed" if gamma == np.pi / 2 else "folded"] = projected_dimensions(vertices)
        if progress and (index % 60 == 0 or index == len(angles) - 1):
            progress(index + 1, len(angles))

    collisions = sum(counts[name] for name in COLLISION_TYPES)
    rechecked_collisions = sum(recheck_counts[name] for name in COLLISION_TYPES)
    unexpected = sum(counts[name] + recheck_counts[name] for name in
                     ("unexpected_edge_contact", "unexpected_point_contact"))
    unresolved = bool(failures or counts["inconclusive"] or recheck_failures or recheck_counts["inconclusive"])
    if collisions or rechecked_collisions:
        status = "collision_detected"
    elif unresolved:
        status = "inconclusive"
    elif unexpected:
        status = "unexpected_contact_detected"
    else:
        status = "no_flagged_events_at_sampled_states"
    return {
        "status": status, "mesh_diameter": scale,
        "nominal_length_tolerance": RELATIVE_TOLERANCE * scale,
        "roundoff_length_threshold": ROUNDOFF_RELATIVE * scale,
        "states_requested": len(angles), "states_pair_checks_complete": len(angles) - len(failures),
        "states_successfully_checked_conclusively": sum(s["status"] == "conclusive" for s in states),
        "states_without_flagged_events": sum(s["status"] == "conclusive" and not any(
            s["counts_by_event_type"].get(name, 0) for name in FLAGGED_TYPES) for s in states),
        "unordered_panel_pairs_per_state": len(pairs), "total_pair_checks": sum(counts.values()),
        "counts_by_event_type": dict(counts),
        "has_confirmed_collision": bool(collisions or rechecked_collisions),
        "has_confirmed_collision_at_primary_samples": bool(collisions),
        "has_confirmed_collision_at_nearby_rechecks": bool(rechecked_collisions),
        "has_unexpected_contact": bool(unexpected),
        "has_inconclusive_checks": unresolved,
        "fold_or_geometry_failures": failures, "flagged_events": events,
        "first_flagged_event": events[0] if events else None,
        "nearby_rechecks": {"gamma_offset_radians": RECHECK_OFFSET,
                            "additional_fold_states": len(recheck_cache),
                            "pair_counts_by_event_type": dict(recheck_counts),
                            "fold_failures": recheck_failures},
        "measurements_at_prescribed_states": prescribed,
        "states": states, "elapsed_seconds": time.perf_counter() - started,
    }


def save_first_flag(model, result, output_dir, name):
    """Overview and close view of the first flagged pair, with original vertex IDs."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    event = result["first_flagged_event"]
    path = output_dir / f"{name}_first_flag.png"
    if event is None:
        path.unlink(missing_ok=True)
        result["first_flag_plot"] = None
        return
    try:
        v = model.fold(event["gamma_radians"])
    except GeometryError as error:
        path.unlink(missing_ok=True)
        result["first_flag_plot"] = {"error": str(error)}
        return
    ids = event["panel_ids"]
    fig = plt.figure(figsize=(12, 5.5))
    for column, overview in enumerate((True, False), start=1):
        ax = fig.add_subplot(1, 2, column, projection="3d", proj_type="ortho")
        if overview:
            ax.add_collection3d(Poly3DCollection(v[model.faces], facecolors="#b8c3c8",
                                                edgecolors="#6e7e86", alpha=0.15, linewidths=0.5))
        for panel, color in zip(ids, ("#db503d", "#287fbd")):
            polygon = v[model.faces[panel]]
            ax.add_collection3d(Poly3DCollection([polygon], facecolors=color,
                                                edgecolors="#172d38", alpha=0.65, linewidths=1.5))
        ax.legend(handles=[Patch(facecolor=color, label=f"Panel {panel} (row {row}, col {column})")
                           for panel, (row, column), color in zip(
                               ids, event["panel_row_column_zero_based"], ("#db503d", "#287fbd"))],
                  loc="upper left", fontsize=8)
        if not overview:
            for vertex_id in sorted(set(model.faces[ids].ravel())):
                ax.text(*v[vertex_id], str(vertex_id), fontsize=8)
        points = np.asarray(event.get("contact_points", []))
        if len(points):
            ax.scatter(*points.T, color="#111111", s=12)
        visible = v if overview else v[model.faces[ids]].reshape(-1, 3)
        low, high = visible.min(axis=0), visible.max(axis=0)
        center, radius = (low + high) / 2, 0.6 * max(np.ptp(visible, axis=0))
        for setter, mid in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), center):
            setter(mid - radius, mid + radius)
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=32, azim=-55)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_zlabel("z")
        ax.set_title("Mesh context" if overview else "Flagged panels; labels are mesh vertex IDs")
    fig.suptitle(f"{name.capitalize()}: {event['classification']} | "
                 f"gamma={event['gamma_radians']:.9f} rad ({event['gamma_degrees']:.3f} degrees)")
    fig.text(0.5, 0.03, "Zero-thickness sampled diagnostic. Black points show intersection/contact witnesses.",
             ha="center", fontsize=9)
    fig.subplots_adjust(top=0.83, bottom=0.12, left=0.02, right=0.98, wspace=0.1)
    fig.savefig(path, dpi=180)
    plt.close(fig)
    result["first_flag_plot"] = path.name


def run_screen(uniform_report, nonuniform_report, output_dir, progress=None):
    output_dir = Path(output_dir)
    sources = (("uniform", Path(uniform_report), "solver.returned_point"),
               ("nonuniform", Path(nonuniform_report), "selected_feasible_candidate"))
    protect_inputs(output_dir, ("report.json", "uniform_first_flag.png", "nonuniform_first_flag.png"),
                   tuple(source for _, source, _ in sources))
    output_dir.mkdir(parents=True, exist_ok=True)
    designs = {}
    for name, source, point in sources:
        raw = source.read_bytes()
        saved = json.loads(raw)
        e = saved["solver"]["returned_point"] if name == "uniform" else saved[point]
        parameters = e["parameters"]
        try:
            model = MiuraDemo(*parameters_vector(parameters))
            notify = (lambda checked, total: progress(name, checked, total)) if progress else None
            result = screen_model(model, progress=notify)
            save_first_flag(model, result, output_dir, name)
        except GeometryError as error:
            result = {"status": "inconclusive", "initialization_error": str(error),
                      "states_requested": len(GAMMAS), "states_pair_checks_complete": 0,
                      "states_successfully_checked_conclusively": 0, "has_inconclusive_checks": True,
                      "has_confirmed_collision": False, "first_flag_plot": None}
        result["source"] = {"report": str(source.resolve()), "point": point,
                            "sha256": hashlib.sha256(raw).hexdigest(), "parameters": parameters,
                            "input_unchanged": source.read_bytes() == raw}
        designs[name] = result
    clean = all(d["status"] == "no_flagged_events_at_sampled_states" for d in designs.values())
    survives = True if clean else False if designs["nonuniform"]["has_confirmed_collision"] else None
    areas = {name: d.get("measurements_at_prescribed_states", {}).get("folded", {}).get(
        "projected_rectangle_area") for name, d in designs.items()}
    report = {
        "purpose": "standalone post-optimization diagnostic; optimization reports are read-only inputs",
        "upstream_commit": UPSTREAM_COMMIT, "python": platform.python_version(), "numpy": np.__version__,
        "sampling": {"gamma_radians": GAMMAS.tolist(), "states_per_design": len(GAMMAS),
                     "includes_exact_endpoints_and_pi_over_2": True,
                     "nearby_rechecks": "flagged pairs at gamma +/- (pi/360)/10, inside [0,pi]; do not replace samples"},
        "tolerances": {"scale": "maximum distance between any two flat mesh vertices, per design",
                       "relative_length_and_normal_angle": RELATIVE_TOLERANCE,
                       "sensitivity_factors": [1 / SENSITIVITY_FACTOR, 1, SENSITIVITY_FACTOR],
                       "roundoff_relative": ROUNDOFF_RELATIVE,
                       "positive_overlap_area_threshold": "4 * relative_tolerance * mesh_diameter**2",
                       "uncertainty": "tolerance-dependent classifications, near-coplanarity, small overlaps/gaps are inconclusive"},
        "contact_rules": {"shared_features": "only original common vertex IDs and consecutive shared crease IDs",
                          "neighbors": "all unordered pairs checked; no neighboring-pair exclusion",
                          "endpoint": "positive-area coplanar stacking allowed only at exactly gamma=pi",
                          "other_contacts": "unexpected edge/point contacts recorded separately from interior crossings"},
        "designs": designs,
        "comparison": {"folded_areas": areas,
                       "nonuniform_area_reduction_fraction": 1 - areas["nonuniform"] / areas["uniform"]
                       if all(value is not None for value in areas.values()) else None,
                       "gain_survived_sampled_screen": survives},
        "scope": "361 sampled states of the ideal zero-thickness model; no continuous-path, layer-order, or finite-thickness certificate",
    }
    (output_dir / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uniform-report", type=Path, default=Path("outputs/uniform_miura/report.json"))
    parser.add_argument("--nonuniform-report", type=Path, default=Path("outputs/nonuniform_miura/report.json"))
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/collision_screen"))
    args = parser.parse_args()
    report = run_screen(args.uniform_report, args.nonuniform_report, args.output_dir,
                        progress=lambda name, n, total: print(f"{name}: {n}/{total} states checked", flush=True))
    for name, d in report["designs"].items():
        print(f"{name}: {d['status']}; {d['states_successfully_checked_conclusively']}/361 states conclusive")
        print(f"  Counts: {d.get('counts_by_event_type', {})}")
        first = d.get("first_flagged_event")
        if first:
            print(f"  First flag: gamma={first['gamma_radians']:.12g}, panels={first['panel_ids']}, "
                  f"{first['classification']}")
    print(f"Gain survived sampled screen: {report['comparison']['gain_survived_sampled_screen']}")
    print(f"Saved diagnostic to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
