"""Physical invariants and failure cases, independent of upstream validators."""

import hashlib
import json

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo, VENDOR_ROOT
from folding_demo.checks import validate_demo
from folding_demo.geometry import (
    check_geometry, material_area, panel_distances, panel_planarity,
    projected_dimensions, reference_frame,
)


def test_seed_folding_path_and_exact_endpoints():
    model = MiuraDemo()
    assert model.flat_vertices.shape == (25, 3)
    assert model.faces.shape == (16, 4)
    # Known Miura parallelograms: four unit edges, diagonals 1 and sqrt(3).
    distances = panel_distances(model.flat_vertices, model.faces)
    np.testing.assert_allclose(distances[:, :4], 1, rtol=0, atol=1e-12)
    np.testing.assert_allclose(np.sort(distances[:, 4:], axis=1),
                               np.tile([1, np.sqrt(3)], (16, 1)), atol=1e-12)
    assert material_area(model.flat_vertices, model.faces) == pytest.approx(8 * np.sqrt(3))
    report = validate_demo(model)
    assert report["passed"] and report["angle_count"] == 19
    folded = model.fold(np.pi)
    assert projected_dimensions(folded)["projected_rectangle_area"] > 0.1
    assert material_area(folded, model.faces) == pytest.approx(8 * np.sqrt(3))
    # The true endpoint agrees with the one-sided limit of this folding branch.
    np.testing.assert_allclose(model.fold(np.pi - 1e-6), folded, rtol=0, atol=1e-5)


def test_diagonal_check_catches_planar_shear_with_preserved_edges():
    square = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    rhombus = np.array([[0, 0, 0], [1, 0, 0], [1.6, 0.8, 0], [0.6, 0.8, 0]])
    faces = np.array([[0, 1, 2, 3]])
    np.testing.assert_allclose(panel_distances(square, faces)[:, :4],
                               panel_distances(rhombus, faces)[:, :4])
    with pytest.raises(ValueError, match="Geometry check failed"):
        check_geometry(square, rhombus, faces)


def test_planarity_and_invalid_geometry_detection():
    flat = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    faces = np.array([[0, 1, 2, 3]])
    warped = flat.copy()
    warped[3, 2] = 0.1
    assert panel_planarity(warped, faces)[0] > 0.01
    with pytest.raises(ValueError, match="Geometry check failed"):
        check_geometry(flat, warped, faces)
    with pytest.raises(ValueError, match="Degenerate"):
        panel_planarity(np.zeros((4, 3)), faces)
    warped[3, 2] = np.nan
    with pytest.raises(ValueError, match="Nonfinite"):
        check_geometry(flat, warped, faces)


def test_anchor_frame_survives_world_plane_becoming_edge_on():
    model = MiuraDemo()
    folded = model.fold(np.pi)
    # Rotate the whole folded plane edge-on to world XY, then translate it.
    rotation = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
    transformed = folded @ rotation.T + [3, -2, 4]
    assert projected_dimensions(transformed)["projected_rectangle_area"] < 1e-12
    origin, basis = reference_frame(transformed, model.faces[-1])
    recovered = (transformed - origin) @ basis
    np.testing.assert_allclose(recovered, folded, atol=1e-12)
    assert projected_dimensions(recovered)["projected_rectangle_area"] == pytest.approx(
        projected_dimensions(folded)["projected_rectangle_area"]
    )


@pytest.mark.parametrize("gamma", [-0.1, np.pi + 0.1, np.nan, np.inf])
def test_invalid_activation_rejected(gamma):
    with pytest.raises(ValueError, match="gamma"):
        MiuraDemo().fold(gamma)


def test_vendored_snapshot_is_unchanged():
    manifest = json.loads((VENDOR_ROOT / "SHA256SUMS.json").read_text())
    for name, expected in manifest.items():
        assert hashlib.sha256((VENDOR_ROOT / name).read_bytes()).hexdigest() == expected, name
