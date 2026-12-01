"""Bounded compatibility coverage for the direct RFFQM boundary signs."""

from collections import Counter, defaultdict
from dataclasses import replace
from itertools import product

import numpy as np
from scipy.stats import qmc

from folding_demo.adapter import GeneralBoundaryRFFQM, march_boundary
from folding_demo.checks import validate_demo
from folding_demo.config import HISTORICAL_SIGNS
from folding_demo.evaluate import evaluate_design, flat_features
from folding_demo.geometry import GeometryError

PILOT_SEED = 94322
PILOT_DRAW_COUNT = 32
MAX_MODES = 8


def pilot_seeds(controls):
    """Use each lifted reference and a fixed 32-vector asymmetric design."""
    seeds = [(name, tuple(x)) for name, x in controls.items()]
    base = list(controls.values())
    draws = qmc.Sobol(d=26, scramble=True, seed=PILOT_SEED).random_base2(5)
    for i, u in enumerate(draws):
        x = np.array(base[i % len(base)])
        if i < 24:
            radius = np.deg2rad((.5, 3., 12.)[i // 8])
            x[:8] = np.clip(x[:8] + .2 * (2*u[:8]-1), .5, 2.)
            x[8:] += radius * (2*u[8:]-1)
            source = "incumbent_asymmetric"
        else:
            x[:8] = .5 + 1.5*u[:8]
            x[8:] = np.deg2rad(20. + 140.*u[8:])
            source = "absolute_asymmetric"
        seeds.append((source, tuple(map(float, x))))
    return seeds


def pilot_assignment(job):
    signs, seeds, original = job
    config = replace(original, boundary_signs=signs, interior_signs=None, rotation_signs=None)
    failures = Counter()
    folds, rotations = [], []
    marches, meshes, panel_limited, feasible = 0, 0, 0, 0
    marched_modes = set()
    for i, (_, x) in enumerate(seeds):
        try:
            m = march_boundary(np.asarray(x[8:]).reshape(9, 2), signs)
        except GeometryError as error:
            failures[str(error).split(":")[0]] += 1
            continue
        marches += 1
        interior = tuple(map(int, m.sigmas[1:4, 1:4].ravel()))
        marched_modes.add(interior)
        try:
            model = GeneralBoundaryRFFQM.from_vector(x, signs, marched=m)
            f = flat_features(model.flat_vertices, model.faces)
        except GeometryError as error:
            failures[str(error).split(":")[0]] += 1
            continue
        meshes += 1
        tol = config.feasibility_tolerance
        within = (f["minimum_edge_length"] >= config.min_panel_edge * (1-tol)
                  and f["maximum_edge_length"] <= config.max_panel_edge * (1+tol)
                  and f["minimum_acute_corner_angle_degrees"] >= np.rad2deg(config.min_corner_angle)*(1-tol)
                  and f["maximum_acute_corner_angle_degrees"] <= np.rad2deg(config.max_corner_angle)*(1+tol))
        panel_limited += int(within)
        row = evaluate_design(x, config)
        if not row["geometry_valid"]:
            failures[row["failure_reason"].split(":")[0]] += 1
            continue
        measured = row["measurements"]
        rotation = measured["rotation_signs"]
        if 0 in rotation:
            failures["Zero signed rotation in deployment"] += 1
            continue
        feasible += int(row["numerically_feasible"])
        rotations.append(rotation)
        folds.append({"seed_index": i, "x": x, "boundary_signs": signs, "interior_signs": interior,
                      "rotation_signs": rotation, "within_panel_limits": bool(within),
                      "numerically_feasible": row["numerically_feasible"],
                      "violation": row["max_normalized_violation"],
                      "footprint": measured["folded"]["projected_rectangle_area"]})
    row = {"boundary_signs": signs, "seeds_tried": len(seeds), "compatible_angle_marches": marches,
           "valid_flat_meshes": meshes,
           "within_panel_limits": panel_limited, "valid_deployed_and_closed": len(folds),
           "numerically_feasible": feasible, "marched_interior_modes": sorted(marched_modes),
           "measured_rotation_patterns": sorted(set(rotations)), "failures": dict(failures)}
    return row, folds


def run_pilot(controls, config, executor):
    seeds = pilot_seeds(controls)
    jobs = [(signs, seeds, config) for signs in product((-1, 1), repeat=9)]
    assignments, seeds_with_geometry = [], []
    for row, candidates in executor.map(pilot_assignment, jobs, chunksize=4):
        assignments.append(row)
        seeds_with_geometry.extend(candidates)
    return {"seed": PILOT_SEED, "seeds": [{"kind": name, "x": x} for name, x in seeds],
            "assignments": assignments, "candidates": seeds_with_geometry}


def select_modes(pilot, historical_rotation):
    by_mode = defaultdict(list)
    for c in pilot["candidates"]:
        if c["rotation_signs"] != historical_rotation:
            by_mode[c["interior_signs"], c["rotation_signs"]].append(c)
    quality = lambda c: (c["violation"], c["footprint"])
    modes = sorted((sorted(points, key=quality) for points in by_mode.values()), key=lambda p: quality(p[0]))
    selected = modes[:MAX_MODES//2]
    remaining = modes[MAX_MODES//2:]
    while remaining and len(selected) < MAX_MODES:
        def distance(points):
            signs = points[0]["rotation_signs"]
            return min(sum(x != y for x, y in zip(signs, m[0]["rotation_signs"], strict=True)) for m in selected)
        index = max(range(len(remaining)), key=lambda i: (distance(remaining[i]), -i))
        selected.append(remaining.pop(index))
    return selected


def validate_mixed_example(pilot, historical_rotation):
    alternatives = [p for p in pilot["candidates"]
                    if p["interior_signs"] != HISTORICAL_SIGNS and p["rotation_signs"] != historical_rotation]
    failed, probes = [], {}
    for p in sorted(alternatives, key=lambda p: (p["violation"], p["footprint"])):
        model = GeneralBoundaryRFFQM.from_vector(p["x"], p["boundary_signs"])
        try:
            return {"design": p, "check": validate_demo(model), "prior_failures": failed,
                    "rejection_probes": probes}
        except GeometryError as error:
            reason = str(error)
            failed.append({"design": p, "reason": reason})
            stage = "upstream" if "upstream" in reason else "signed_motion" if "Signed crease" in reason else "geometry"
            if stage not in probes:
                probes[stage] = {"design": p, "reason": reason, "comparison": model.upstream_roundoff_probe()}
    return {"design": None, "prior_failures": failed, "rejection_probes": probes}
