"""Reusable, independently measured design evaluation (no optimizer involved)."""

import numpy as np

from .adapter import MiuraDemo
from .config import UniformMiuraConfig
from .geometry import (
    GeometryError, TOLERANCE, check_geometry, material_area, panel_distances,
    projected_dimensions,
)


def parameters_dict(x):
    a, b, alpha = map(float, x)
    return {"a": a, "b": b, "alpha_radians": alpha,
            "alpha_degrees": float(np.rad2deg(alpha))}


def evaluate_design(x, config=None):
    """Rebuild one float64 design and check flat/deployed/exact-folded states.

    Geometry validity and numerical feasibility are separate. Expected geometry
    failures have a reason and no measurements; programming errors propagate.
    Full sampled-path validation is a separate final acceptance check.
    """
    config = config or UniformMiuraConfig()
    x = np.asarray(x, dtype=np.float64)
    if x.shape != (3,):
        raise ValueError("Expected a, b, alpha as a three-element vector")
    if not np.all(np.isfinite(x)):
        return {"parameters": None, "geometry_valid": False,
                "numerically_feasible": False, "failure_reason": "Nonfinite parameters",
                "measurements": None, "max_normalized_violation": None}
    result = {"parameters": parameters_dict(x), "geometry_valid": False,
              "numerically_feasible": False, "failure_reason": None,
              "measurements": None, "max_normalized_violation": None}
    stage = "seed construction"
    try:
        model = MiuraDemo(*x)
        states = {"flat": model.flat_vertices}
        stage = "deployed gamma=pi/2 state"
        states["deployed"] = model.fold(config.deployed_gamma)
        stage = "exact gamma=pi endpoint"
        states["folded"] = model.fold(config.folded_gamma)
        stage = "independent rigidity and planarity"
        residuals = {name: check_geometry(model.flat_vertices, vertices, model.faces)
                     for name, vertices in states.items()}
        scale = float(panel_distances(model.flat_vertices, model.faces)[:, 4:].max())
        plane_errors = {name: float(np.max(np.abs(states[name][:, 2])) / scale)
                        for name in ("flat", "folded")}
        stage = "endpoint coplanarity"
        if max(plane_errors.values()) > TOLERANCE:
            raise GeometryError(f"Endpoint scaled plane distances: {plane_errors}")
        dimensions = {name: projected_dimensions(v) for name, v in states.items()}
        if any(min(d["projected_width"], d["projected_length"]) <= TOLERANCE * scale
               for d in dimensions.values()):
            raise GeometryError("Degenerate projected rectangle")
        area = material_area(model.flat_vertices, model.faces)
        analytic_area = float(16 * x[0] * x[1] * np.sin(x[2]))
        area_error = abs(area - analytic_area) / analytic_area
        stage = "analytic material-area cross-check"
        if not np.isfinite(area) or area_error > TOLERANCE:
            raise GeometryError(f"Relative material-area disagreement: {area_error}")
    except GeometryError as error:
        result["failure_reason"] = f"{stage}: {error}"
        return result

    width = dimensions["deployed"]["projected_width"]
    length = dimensions["deployed"]["projected_length"]
    constraints = {
        "deployed_width": width / config.min_width - 1,
        "deployed_length": length / config.min_length - 1,
        "material_area": 1 - area / config.max_material_area,
    }
    bounds = {}
    for name, value, (lo, hi) in zip(("a", "b", "alpha"), x, config.bounds):
        bounds[f"{name}_lower"] = float((value - lo) / (hi - lo))
        bounds[f"{name}_upper"] = float((hi - value) / (hi - lo))
    violation = max(0.0, -min(*constraints.values(), *bounds.values()))
    result.update({
        "geometry_valid": True,
        "numerically_feasible": violation <= config.feasibility_tolerance,
        "measurements": {"deployed": dimensions["deployed"],
                         "folded": dimensions["folded"],
                         "material_area": area, "analytic_material_area": analytic_area},
        "constraint_margins": {"deployed_width": width - config.min_width,
                               "deployed_length": length - config.min_length,
                               "material_area": config.max_material_area - area},
        "normalized_constraints": constraints,
        "normalized_bound_margins": bounds,
        "max_normalized_violation": float(violation),
        "residuals": {"states": residuals, "scaled_endpoint_plane_distances": plane_errors,
                      "relative_material_area_error": float(area_error)},
    })
    return result
