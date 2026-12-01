"""Reusable, independently measured design evaluation (no optimizer involved)."""

import numpy as np

from .adapter import GeneralBoundaryRFFQM, MiuraDemo
from .config import (ABSOLUTE_SECTORS, BOTTOM_LENGTHS, BOTTOM_OFFSETS, GeneralBoundaryConfig,
                     LEFT_LENGTHS, LEFT_OFFSETS, RFFQM_ANGLE_LIMIT, UniformMiuraConfig,
                     angular_variable, general_boundary_names)
from .projected_coverage import coverage_geometry, target_bounds
from .rffqm_panel_separation import repair_margins
from .rffqm_stowage_box import box_dimensions
from .geometry import (
    GeometryError, TOLERANCE, check_geometry, flat_polygon_areas, material_area,
    panel_corner_angles, panel_distances, projected_dimensions,
)


PARAMETER_NAMES = ("a", "b", "alpha", "delta", "delta2", "s", "t")
NAMED_PARAMETERS = (*PARAMETER_NAMES, *LEFT_LENGTHS, *BOTTOM_LENGTHS, *BOTTOM_OFFSETS, *LEFT_OFFSETS)


def parameter_key(name):
    return f"{name}_radians" if angular_variable(name) else name


def parameters_dict(x, variable_names=PARAMETER_NAMES):
    result = {}
    for name, value in zip(variable_names, x):
        result[parameter_key(name)] = float(value)
        if angular_variable(name):
            result[f"{name}_degrees"] = float(np.rad2deg(value))
    return result


def parameters_vector(parameters, variable_names=None):
    """Recover the full-precision vector in the requested variable order."""
    keys = (map(parameter_key, variable_names) if variable_names is not None
            else (parameter_key(name) for name in default_variable_order(parameters)
                  if parameter_key(name) in parameters))
    return tuple(parameters[key] for key in keys)


def default_variable_order(parameters):
    if BOTTOM_LENGTHS[0] in parameters:
        if parameter_key(ABSOLUTE_SECTORS[0]) in parameters:
            return general_boundary_names(parameters.get("panel_rows", 4), parameters.get("panel_columns", 4))
        left = LEFT_LENGTHS if LEFT_LENGTHS[0] in parameters else ("a",)
        if parameter_key(BOTTOM_OFFSETS[0]) in parameters:
            return (*left, *BOTTOM_LENGTHS, "alpha", *BOTTOM_OFFSETS, *LEFT_OFFSETS)
        return (*left, *BOTTOM_LENGTHS, "alpha", "delta", "s")
    return PARAMETER_NAMES


def model_arguments(parameters):
    for name, fields in (("left_lengths", LEFT_LENGTHS), ("bottom_lengths", BOTTOM_LENGTHS)):
        if any(field in parameters for field in fields):
            parameters[name] = tuple(parameters.pop(field) for field in fields)
    for name, fields in (("left_offsets", LEFT_OFFSETS), ("bottom_offsets", BOTTOM_OFFSETS)):
        if any(field in parameters for field in fields):
            values = [parameters.pop(field) for field in fields]
            parameters[name] = np.asarray(values, dtype=np.float64).reshape(-1, 2)
    return parameters


def build_model(x, config):
    if isinstance(config, GeneralBoundaryConfig):
        return GeneralBoundaryRFFQM.from_vector(x, config.boundary_signs, interior_signs=config.interior_signs,
                                               panel_rows=config.panel_rows, panel_columns=config.panel_columns)
    return MiuraDemo(**model_arguments(dict(zip(config.variable_names, x, strict=True))),
                     panel_rows=config.panel_rows, panel_columns=config.panel_columns)


def model_from_parameters(parameters, **layout):
    if parameter_key(ABSOLUTE_SECTORS[0]) in parameters:
        rows = layout.get("panel_rows", parameters.get("panel_rows", 4))
        columns = layout.get("panel_columns", parameters.get("panel_columns", 4))
        x = parameters_vector(parameters, general_boundary_names(rows, columns))
        return GeneralBoundaryRFFQM.from_vector(x, parameters["boundary_signs"], panel_rows=rows, panel_columns=columns)
    left = LEFT_LENGTHS if any(k in parameters for k in LEFT_LENGTHS) else ("a",)
    bottom = BOTTOM_LENGTHS if any(k in parameters for k in BOTTOM_LENGTHS) else ("b",)
    required = (*left, *bottom, "alpha")
    named = {name: parameters[parameter_key(name)] for name in NAMED_PARAMETERS
             if name in required or parameter_key(name) in parameters}
    return MiuraDemo(**model_arguments(named), **layout)


def flat_features(vertices, faces):
    edges = panel_distances(vertices, faces)[:, :4]
    angles = panel_corner_angles(vertices, faces)
    acute = np.minimum(angles, np.pi - angles)
    return {
        "edge_lengths": edges.tolist(), "corner_angles_radians": angles.tolist(),
        "acute_corner_angles_radians": acute.tolist(),
        "minimum_edge_length": float(edges.min()), "maximum_edge_length": float(edges.max()),
        "minimum_acute_corner_angle_degrees": float(np.rad2deg(acute.min())),
        "maximum_acute_corner_angle_degrees": float(np.rad2deg(acute.max())),
    }


def feature_constraints(features, config):
    """Explicit lower/upper margins for every panel edge and corner.

    Shared edges appear for each incident panel; enforcing both is harmless.
    Physical margins use length units or radians. Normalized margins are >= 0.
    """
    physical, normalized = {}, {}
    for kind, key, low, high in (
        ("edge", "edge_lengths", config.min_panel_edge, config.max_panel_edge),
        ("corner", "acute_corner_angles_radians", config.min_corner_angle, config.max_corner_angle),
    ):
        for panel, values in enumerate(features[key]):
            for corner, value in enumerate(values):
                name = f"panel_{panel}_{kind}_{corner}"
                physical[f"{name}_lower"] = value - low
                physical[f"{name}_upper"] = high - value
                normalized[f"{name}_lower"] = value / low - 1
                normalized[f"{name}_upper"] = 1 - value / high
    return physical, normalized


def evaluate_design(x, config=None, *, model=None):
    """Rebuild one float64 design and check flat/deployed/exact-folded states.

    Geometry validity and numerical feasibility are separate. Expected geometry
    failures have a reason and no measurements; programming errors propagate.
    Full sampled-path validation is a separate final acceptance check.
    """
    config = config or UniformMiuraConfig()
    x = np.asarray(x, dtype=np.float64)
    if x.shape != (len(config.variable_names),):
        raise ValueError(f"Expected parameters {config.variable_names}")
    if not np.all(np.isfinite(x)):
        return {"parameters": None, "geometry_valid": False,
                "numerically_feasible": False, "failure_reason": "Nonfinite parameters",
                "measurements": None, "max_normalized_violation": None}
    result = {"parameters": parameters_dict(x, config.variable_names), "geometry_valid": False,
              "numerically_feasible": False, "failure_reason": None,
              "measurements": None, "max_normalized_violation": None}
    direct = isinstance(config, GeneralBoundaryConfig)
    if direct:
        result["parameters"]["boundary_signs"] = config.boundary_signs
        if (config.panel_rows, config.panel_columns) != (4, 4):
            result["parameters"].update(panel_rows=config.panel_rows, panel_columns=config.panel_columns)
    stage = "seed construction"
    try:
        model = build_model(x, config) if model is None else model
        states = {"flat": model.flat_vertices}
        stage = "deployed gamma=pi/2 state"
        states["deployed"] = model.fold(config.deployed_gamma)
        if direct:
            rotation_signs = model.crease_signature(states["deployed"])
            if config.rotation_signs is not None and rotation_signs != config.rotation_signs:
                raise GeometryError("Measured crease senses changed from the prescribed mode")
        stage = "exact gamma=pi endpoint"
        states["folded"] = model.fold(config.folded_gamma)
        stage = "independent rigidity and planarity"
        residuals = {name: check_geometry(model.flat_vertices, vertices, model.faces)
                     for name, vertices in states.items()}
        deployment_samples = []
        target = (target_bounds(states["deployed"], config.coverage_target)
                  if config.coverage_target is not None else None)
        if config.deployment_gammas is not None:
            stage = "deployment activation grid geometry"
            for gamma in config.deployment_gammas:
                v = states["deployed"] if gamma == config.deployed_gamma else model.fold(gamma)
                deployment_samples.append({"activation_gamma_radians": float(gamma),
                                           **projected_dimensions(v),
                                           "geometry_residuals": check_geometry(model.flat_vertices, v, model.faces)})
                if target is not None:
                    deployment_samples[-1]["coverage"] = coverage_geometry(v, model.faces, target)
        stowage_samples = []
        if config.stowage_gammas is not None:
            stage = "stowage activation grid geometry"
            for gamma in config.stowage_gammas:
                v = states["folded"] if gamma == config.folded_gamma else model.fold(gamma)
                stowage_samples.append({"activation_gamma_radians": float(gamma),
                                        **projected_dimensions(v),
                                        "geometry_residuals": check_geometry(model.flat_vertices, v, model.faces)})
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
        stage = "flat polygon material-area cross-check"
        polygon_areas = flat_polygon_areas(model.flat_vertices, model.faces)
        polygon_area = float(polygon_areas.sum())
        if not np.isfinite(area) or not np.isfinite(polygon_area) or np.any(polygon_areas <= 0):
            raise GeometryError("Nonpositive or nonfinite flat panel area")
        polygon_error = abs(area - polygon_area) / polygon_area
        if polygon_error > TOLERANCE:
            raise GeometryError(f"Relative polygon material-area disagreement: {polygon_error}")
        analytic_area, area_error = None, None
        if not (model.has_independent_lengths or model.has_sector_offsets or np.any(x[3:])):
            stage = "analytic uniform material-area cross-check"
            analytic_area = float(config.panel_rows * config.panel_columns * x[0] * x[1] * np.sin(x[2]))
            area_error = abs(area - analytic_area) / analytic_area
            if area_error > TOLERANCE:
                raise GeometryError(f"Relative material-area disagreement: {area_error}")
        stage = "flat panel features"
        features = flat_features(model.flat_vertices, model.faces)
        box_gammas = getattr(config, "fixed_box_gammas", ())
        box = None
        if box_gammas:
            stage = "fixed stowage box geometry"
            box = box_dimensions(model, box_gammas, folded=states["folded"])
        stage = "targeted panel separation"
        samples = getattr(config, "separation_samples", ())
        if samples:
            separation_margins, separation_constraints = repair_margins(model, samples)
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
    margins = {"deployed_width": width - config.min_width,
               "deployed_length": length - config.min_length,
               "material_area": config.max_material_area - area}
    if config.deployment_gammas is not None:
        constraints = {"material_area": 1 - area / config.max_material_area}
        for i, sample in enumerate(deployment_samples):
            for dimension, minimum in (("width", config.min_width), ("length", config.min_length)):
                name = f"activation_sample_{i}_{dimension}"
                value = sample[f"projected_{dimension}"]
                constraints[name] = value / minimum - 1
                margins[name] = value - minimum
            if config.min_coverage is not None:
                name = f"activation_sample_{i}_coverage"
                constraints[name] = sample["coverage"] / config.min_coverage - 1
                margins[name] = sample["coverage"] - config.min_coverage
    if config.max_folded_footprint is not None:
        footprint = dimensions["folded"]["projected_rectangle_area"]
        constraints["folded_footprint"] = 1 - footprint / config.max_folded_footprint
        margins["folded_footprint"] = config.max_folded_footprint - footprint
    for i, sample in enumerate(stowage_samples):
        name = f"stowage_sample_{i}_height"
        height = sample["normal_extent"]
        constraints[name] = 1 - height / config.max_stowage_height
        margins[name] = config.max_stowage_height - height
    if box is not None and config.fixed_box_height_limit is not None:
        limit = config.fixed_box_height_limit
        margins["fixed_box_height"] = limit - box["height"]
        constraints["fixed_box_height"] = 1 - box["height"] / limit
    if config.enforce_panel_limits:
        feature_margins, feature_normalized = feature_constraints(features, config)
        margins.update(feature_margins)
        constraints.update(feature_normalized)
    if samples:
        margins.update(separation_margins)
        constraints.update(separation_constraints)
    if "s" in config.variable_names:
        delta, split = x[config.variable_names.index("delta")], x[config.variable_names.index("s")]
        for name, value in (("delta_plus_s", delta + split), ("delta_minus_s", delta - split)):
            for side, margin in (("lower", RFFQM_ANGLE_LIMIT + value), ("upper", RFFQM_ANGLE_LIMIT - value)):
                margins[f"{name}_{side}"] = float(margin)
                constraints[f"{name}_{side}"] = float(margin / (2 * RFFQM_ANGLE_LIMIT))
    deviation = getattr(config, "max_side_deviation", None)
    if deviation is not None:
        for side, lengths in (("left", model.left_lengths), ("bottom", model.bottom_lengths)):
            mean = np.mean(lengths)
            for i, length in enumerate(lengths):
                for bound, margin in (("lower", length - (1 - deviation) * mean),
                                      ("upper", (1 + deviation) * mean - length)):
                    name = f"{side}_{i}_mean_envelope_{bound}"
                    margins[name] = float(margin)
                    constraints[name] = float(margin / mean)
    bounds = {}
    for name, value, (lo, hi) in zip(config.variable_names, x, config.bounds):
        bounds[f"{name}_lower"] = float((value - lo) / (hi - lo))
        bounds[f"{name}_upper"] = float((hi - value) / (hi - lo))
    violation = max(0.0, -min(*constraints.values(), *bounds.values()))
    result.update({
        "geometry_valid": True,
        "numerically_feasible": violation <= config.feasibility_tolerance,
        "measurements": {"deployed": dimensions["deployed"],
                         "folded": dimensions["folded"],
                         "material_area": area, "analytic_material_area": analytic_area,
                         "polygon_material_area": polygon_area,
                         "flat_panel_polygon_areas": polygon_areas.tolist(),
                         "flat_mesh_features": features},
        "constraint_margins": margins,
        "normalized_constraints": constraints,
        "normalized_bound_margins": bounds,
        "max_normalized_violation": float(violation),
        "residuals": {"states": residuals, "scaled_endpoint_plane_distances": plane_errors,
                      "relative_material_area_error": area_error,
                      "relative_polygon_area_error": float(polygon_error)},
    })
    if config.deployment_gammas is not None:
        result["measurements"]["deployment_samples"] = deployment_samples
    if config.stowage_gammas is not None:
        result["measurements"]["stowage_samples"] = stowage_samples
    if box is not None:
        result["measurements"]["fixed_box"] = box
    if target is not None:
        result["measurements"]["coverage_target_bounds"] = target.tolist()
    if direct:
        result["measurements"]["interior_signs"] = model.interior_signs
        result["measurements"]["rotation_signs"] = rotation_signs
    return result
