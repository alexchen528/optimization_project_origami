"""Run independent rigidity, planarity, endpoint, and repeatability checks."""

import json

import numpy as np

from .adapter import GeneralBoundaryRFFQM, MiuraDemo, RFFQM
from .geometry import GeometryError, TOLERANCE, check_geometry, panel_distances, projected_dimensions

CHECK_ANGLES = np.unique(np.r_[np.linspace(0, np.pi, 17), 1e-6, np.pi - 1e-6])


def compare_upstream_interior(model):
    """Check adapter arithmetic against the intact pinned engine away from endpoints."""
    original = RFFQM(model._engine.initial_dots.copy(), sigmas=model._engine.sigmas.copy())
    scale = panel_distances(model.flat_vertices, model.faces)[:, 4:].max()
    records = []
    for gamma in (0.15, 0.7, np.pi / 2, 2.8):
        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                raw = original.set_gamma(gamma, should_center=False).dots.T
        except FloatingPointError as error:
            raise GeometryError(f"Upstream comparison at gamma={gamma}: {error}") from error
        reference = (raw - model.origin) @ model.basis
        error = float(np.max(np.abs(model.fold(gamma) - reference)) / scale)
        if not np.isfinite(error) or error > TOLERANCE:
            raise GeometryError(f"Adapter/upstream mismatch at gamma={gamma}: {error}")
        records.append({"gamma_radians": float(gamma), "max_scaled_coordinate_error": error})
    return {"passed": True, "tolerance": TOLERANCE, "states": records,
            "max_scaled_coordinate_error": max(r["max_scaled_coordinate_error"] for r in records)}


def validate_demo(model):
    records = []
    for gamma in CHECK_ANGLES:
        vertices = model.fold(gamma)
        record = {"gamma_radians": float(gamma)}
        record.update(check_geometry(model.flat_vertices, vertices, model.faces))
        records.append(record)

    flat, partial, folded = [model.fold(g) for g in (0, np.pi / 2, np.pi)]
    if not np.allclose(flat, model.flat_vertices, rtol=0, atol=TOLERANCE):
        raise GeometryError("gamma=0 does not reproduce the flat seed")
    # All vertices, not just individual panels, must lie in the anchor plane at
    # both endpoints. Test the exact pi endpoint, with no partial-fold substitute.
    for endpoint in (flat, folded):
        if np.max(np.abs(endpoint[:, 2])) > TOLERANCE:
            raise GeometryError("Endpoint does not lie in the declared folded plane")
        if min(projected_dimensions(endpoint)[key] for key in
               ("projected_width", "projected_length")) <= TOLERANCE:
            raise GeometryError("Endpoint has a degenerate projected footprint")
    if projected_dimensions(partial)["normal_extent"] <= 1e-3:
        raise GeometryError("Partial configuration is unexpectedly flat")
    repeated = model.fold(np.pi / 2)
    repeat_error = float(np.max(np.abs(partial - repeated)))
    if repeat_error > TOLERANCE:
        raise GeometryError("Folding depends on call history")
    report = {
        "passed": True,
        "panel_count": len(model.faces),
        "angle_count": len(records),
        "tolerance": TOLERANCE,
        "max_relative_edge_error": max(r["max_relative_edge_error"] for r in records),
        "max_relative_diagonal_error": max(r["max_relative_diagonal_error"] for r in records),
        "max_scaled_planarity_error": max(r["max_scaled_planarity_error"] for r in records),
        "max_repeat_coordinate_error": repeat_error,
        "max_folded_plane_distance": float(np.max(np.abs(folded[:, 2]))),
        "states": records,
        "collision_status": "not screened; endpoint stacking allowed in zero-thickness model",
    }
    if model.has_independent_lengths or model.has_sector_offsets or any((model.delta, model.delta2, model.s, model.t)):
        report["upstream_interior_agreement"] = compare_upstream_interior(model)
    if isinstance(model, GeneralBoundaryRFFQM):
        report["signed_motion"] = model.check_signed_motion()
    return report


def main():
    print(json.dumps(validate_demo(MiuraDemo()), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
