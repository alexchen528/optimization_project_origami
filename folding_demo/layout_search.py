"""Sobol sampling of Miura shape, followed by analytic sizing for each case."""

from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.stats import qmc

from .evaluate import evaluate_design


@dataclass(frozen=True)
class ReferenceShape:
    sample: int
    parameters: tuple
    material: float
    footprint: float
    edges: tuple
    corners: tuple
    spans: dict


def shape_bounds(config):
    (a_min, a_max), (b_min, b_max), *angles = config.bounds
    return [tuple(np.log([a_min / b_max, a_max / b_min])), *angles]


def shape_parameters(coordinates):
    log_ratio, *angles = coordinates
    root = sqrt(np.exp(log_ratio))
    return (root, 1 / root, *map(float, angles))


def sobol_shapes(config, count, seed):
    """Use nested prefixes, with log(a/b) and uniformly sampled design angles."""
    if count < 1 or count & (count - 1):
        raise ValueError("Sobol count must be a power of two")
    low, high = np.array(shape_bounds(config)).T
    points = qmc.Sobol(d=len(low), scramble=True, seed=seed).random_base2(count.bit_length() - 1)
    for coordinates in qmc.scale(points, low, high):
        yield shape_parameters(coordinates)


def measure_reference(x, config, index):
    evaluation = evaluate_design(x, config)
    if not evaluation["geometry_valid"]:
        return None, {"sample": index, "parameters": x, "reason": evaluation["failure_reason"]}
    m = evaluation["measurements"]
    f = m["flat_mesh_features"]
    spans = {
        0.0: (m["deployed"]["projected_width"], m["deployed"]["projected_length"]),
        5.0: tuple(min(d[f"projected_{axis}"] for d in m["deployment_samples"]) for axis in ("width", "length")),
    }
    corners = np.asarray(f["acute_corner_angles_radians"])
    return ReferenceShape(index, x, m["material_area"], m["folded"]["projected_rectangle_area"],
                          (f["minimum_edge_length"], f["maximum_edge_length"]),
                          (float(corners.min()), float(corners.max())), spans), None


def reference_shapes(config, count, seed):
    """Measure once at all five angles, independently of any physical limits."""
    shapes, failures = [], []
    for index, x in enumerate(sobol_shapes(config, count, seed), start=1):
        shape, failure = measure_reference(x, config, index)
        if failure:
            failures.append(failure)
        else:
            shapes.append(shape)
    return shapes, failures


def size_shape(shape, config, half_width):
    """Evaluate all size and angle limits at the smallest lower-feasible scale."""
    a, b, *angles = shape.parameters
    (a_min, a_max), (b_min, b_max) = config.bounds[:2]
    width, length = shape.spans[half_width]
    edge_min, edge_max = shape.edges
    corner_min, corner_max = shape.corners
    min_scale = max(a_min / a, b_min / b, config.min_width / width, config.min_length / length,
                    config.min_panel_edge / edge_min)
    bound_scale = min(a_max / a, b_max / b)
    max_scale = min(bound_scale, config.max_panel_edge / edge_max,
                    sqrt(config.max_material_area / shape.material))
    # Infeasible shapes still supply legitimate SLSQP starts. Clip only the
    # common scale to the a,b box, preserving the sampled ratio and angles.
    s = min(min_scale, bound_scale)
    x = (float(np.clip(a * s, a_min, a_max)), float(np.clip(b * s, b_min, b_max)), *angles)
    margins = {
        "width": s * width / config.min_width - 1,
        "length": s * length / config.min_length - 1,
        "material": 1 - shape.material * s**2 / config.max_material_area,
        "edge_lower": edge_min * s / config.min_panel_edge - 1,
        "edge_upper": 1 - edge_max * s / config.max_panel_edge,
        "corner_lower": corner_min / config.min_corner_angle - 1,
        "corner_upper": 1 - corner_max / config.max_corner_angle,
    }
    violation = max(0.0, -min(margins.values()))
    return {"source": "sobol", "sample": shape.sample, "x": x,
            "required_scale": min_scale, "maximum_scale": max_scale, "start_scale": s,
            "scaled_area": shape.footprint * s**2, "scaled_material": shape.material * s**2,
            "normalized_margins": margins,
            "max_normalized_violation": violation,
            "numerically_feasible": violation <= config.feasibility_tolerance}


def promising_starts(sized, limit, bounds, *, area_key="scaled_area"):
    """Cover log-ratio quartiles, then fill the remaining slots by global rank."""
    ranked = sorted(sized, key=lambda row: (not row["numerically_feasible"],
                    0.0 if row["numerically_feasible"] else row["max_normalized_violation"],
                    row[area_key], row["sample"]))
    (a_min, a_max), (b_min, b_max) = bounds[:2]
    cutoffs = np.linspace(np.log(a_min / b_max), np.log(a_max / b_min), 5)[1:-1]
    quartile_leaders = {}
    for row in ranked:
        a, b = row["x"][:2]
        quartile = int(np.searchsorted(cutoffs, np.log(a / b), side="right"))
        quartile_leaders.setdefault(quartile, row)
    starts = {}
    for row in (*quartile_leaders.values(), *ranked):
        starts.setdefault(row["x"], row)
        if len(starts) == limit:
            break
    return list(starts.values())
