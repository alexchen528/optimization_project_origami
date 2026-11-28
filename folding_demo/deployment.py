"""Activation-window grids and independent dense deployed-span measurements."""

import numpy as np

from .adapter import MiuraDemo
from .geometry import GeometryError, check_geometry, projected_dimensions
from .projected_coverage import coverage_geometry, target_bounds


def activation_grid(half_width_degrees, count):
    """Gamma is an activation value around pi/2, never a crease-design delta."""
    if not np.isfinite(half_width_degrees) or not 0 <= half_width_degrees < 90:
        raise ValueError("Activation half-width must be finite and in [0,90) degrees")
    if half_width_degrees == 0:
        return (float(np.pi / 2),)
    if count < 3 or count % 2 != 1:
        raise ValueError("A nonzero activation window needs an odd sample count >=3")
    half_width = np.deg2rad(half_width_degrees)
    values = np.linspace(np.pi / 2 - half_width, np.pi / 2 + half_width, count)
    values[count // 2] = np.pi / 2
    return tuple(map(float, values))


def check_deployment_window(x, config, half_width_degrees):
    """Rebuild once, reuse its flat frame, check 401 activation values (or one).

    Coverage passes only if the *original* signed span margins are nonnegative.
    Numerical feasibility is also reported separately at the existing tolerance.
    This is sampled coverage verification, not a continuous interval certificate.
    """
    angles = activation_grid(half_width_degrees, 401)
    model = MiuraDemo(*x, panel_rows=config.panel_rows, panel_columns=config.panel_columns)
    target = (target_bounds(model.fold(config.deployed_gamma), config.coverage_target)
              if config.coverage_target is not None else None)
    states, failures = [], []
    maxima = {}
    for gamma in angles:
        try:
            vertices = model.fold(gamma)
            residuals = check_geometry(model.flat_vertices, vertices, model.faces)
        except GeometryError as error:
            failures.append({"activation_gamma_radians": gamma, "reason": str(error)})
            continue
        for key, value in residuals.items():
            maxima[key] = max(maxima.get(key, 0.0), value)
        d = projected_dimensions(vertices)
        width, length = d["projected_width"], d["projected_length"]
        states.append({"activation_gamma_radians": gamma,
                       "activation_gamma_degrees": float(np.rad2deg(gamma)),
                       "deployed_width": width, "deployed_length": length,
                       "signed_width_margin": width - config.min_width,
                       "signed_length_margin": length - config.min_length,
                       "normalized_width_margin": width / config.min_width - 1,
                       "normalized_length_margin": length / config.min_length - 1})
        if target is not None:
            states[-1]["coverage"] = coverage_geometry(vertices, model.faces, target)

    def worst(dimension):
        if not states:
            return None
        row = min(states, key=lambda s: s[f"deployed_{dimension}"])
        return {"value": row[f"deployed_{dimension}"],
                "centimeters": row[f"deployed_{dimension}"] * config.centimeters_per_unit,
                "activation_gamma_radians": row["activation_gamma_radians"],
                "activation_gamma_degrees": row["activation_gamma_degrees"],
                "signed_margin": row[f"signed_{dimension}_margin"],
                "normalized_margin": row[f"normalized_{dimension}_margin"]}

    width, length = worst("width"), worst("length")
    minima = [(width, "width"), (length, "length")]
    coverage_record = {}
    if target is not None:
        coverage = None
        if states:
            row = min(states, key=lambda s: s["coverage"])
            coverage = {"value": row["coverage"], "activation_gamma_radians": row["activation_gamma_radians"],
                        "activation_gamma_degrees": row["activation_gamma_degrees"]}
            if config.min_coverage is not None:
                coverage.update(signed_margin=row["coverage"] - config.min_coverage,
                                normalized_margin=row["coverage"] / config.min_coverage - 1)
                minima.append((coverage, "coverage"))
        coverage_record = {"worst_coverage": coverage, "coverage_target_bounds": target.tolist()}
    worst_violation = None
    if states:
        minimum, dimension = min(minima, key=lambda item: item[0]["normalized_margin"])
        if minimum["normalized_margin"] < 0:
            worst_violation = {**minimum, "dimension": dimension}
    violation = max(0.0, -minimum["normalized_margin"]) if states else None
    return {"passed": bool(not failures and states and worst_violation is None),
            "numerically_feasible_at_existing_tolerance": bool(not failures and states and violation <= config.feasibility_tolerance),
            "activation_window_half_width_degrees": half_width_degrees,
            "samples_requested": len(angles), "samples_successfully_checked": len(states),
            "worst_width": width, "worst_length": length, "worst_violation": worst_violation,
            "max_normalized_deployment_violation": violation, "geometry_failures": failures,
            "max_geometry_residuals": maxima, "states": states, **coverage_record}
