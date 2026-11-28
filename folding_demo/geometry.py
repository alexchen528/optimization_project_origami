"""Independent NumPy measurements; no upstream validity/plotting routines."""

from numbers import Integral

import numpy as np

# Cyclic face order: four edges followed by the two diagonals.
PAIRS = np.array([(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)])
TOLERANCE = 1e-10


class GeometryError(ValueError):
    """Expected invalid or numerically unresolved geometry, not a code error."""


def validate_panel_layout(rows, columns):
    if any(not isinstance(n, Integral) or n < 2 for n in (rows, columns)):
        raise ValueError("Panel rows and columns must be integers >= 2")


def panel_distances(vertices, faces):
    panels = np.asarray(vertices)[faces]
    return np.linalg.norm(panels[:, PAIRS[:, 0]] - panels[:, PAIRS[:, 1]], axis=2)


def panel_planarity(vertices, faces):
    """Fourth-vertex distance from the first-three plane / longest diagonal."""
    panels = np.asarray(vertices)[faces]
    u = panels[:, 1] - panels[:, 0]
    v = panels[:, 2] - panels[:, 0]
    w = panels[:, 3] - panels[:, 0]
    normal = np.cross(u, v)
    norm = np.linalg.norm(normal, axis=1)
    scale = panel_distances(vertices, faces)[:, 4:].max(axis=1)
    if np.any(scale <= 0) or np.any(norm <= 1e-12 * scale**2):
        raise GeometryError("Degenerate panel cannot define a plane")
    return np.abs(np.einsum("ij,ij->i", normal, w)) / (norm * scale)


def check_geometry(flat_vertices, vertices, faces, tolerance=TOLERANCE):
    """Raise on failed rigidity or planarity; return dimensionless residuals."""
    if not np.all(np.isfinite(vertices)) or not np.all(np.isfinite(flat_vertices)):
        raise GeometryError("Nonfinite coordinates")
    initial = panel_distances(flat_vertices, faces)
    if np.any(initial <= 0):
        raise GeometryError("Zero panel edge or diagonal")
    relative_error = np.abs(panel_distances(vertices, faces) - initial) / initial
    report = {
        "max_relative_edge_error": float(relative_error[:, :4].max()),
        "max_relative_diagonal_error": float(relative_error[:, 4:].max()),
        "max_scaled_planarity_error": float(panel_planarity(vertices, faces).max()),
    }
    if max(report.values()) > tolerance:
        raise GeometryError(f"Geometry check failed (tolerance {tolerance}): {report}")
    return report


def reference_frame(vertices, face):
    """Origin at corner 0; x along 0->1; y toward 3, orthogonalized to x."""
    p = np.asarray(vertices)[face]
    x = p[1] - p[0]
    x = x / np.linalg.norm(x)
    y = p[3] - p[0]
    y = y - np.dot(y, x) * x
    if np.linalg.norm(y) <= 1e-12 * np.linalg.norm(p[3] - p[0]):
        raise GeometryError("Degenerate anchor panel")
    y = y / np.linalg.norm(y)
    return p[0].copy(), np.column_stack((x, y, np.cross(x, y)))


def projected_dimensions(vertices):
    """Axis-aligned bounding rectangle in the declared anchor frame, not union area."""
    width, length, depth = np.ptp(vertices, axis=0)
    return {
        "projected_width": float(width),
        "projected_length": float(length),
        "projected_rectangle_area": float(width * length),
        "normal_extent": float(depth),
    }


def material_area(vertices, faces):
    p = np.asarray(vertices)[faces]
    return float(0.5 * np.sum(
        np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        + np.linalg.norm(np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]), axis=1)
    ))


def panel_corner_angles(vertices, faces):
    """All four interior angles of each convex, cyclic panel, in radians.

    Reject concave/degenerate polygons rather than treating a reflex corner as
    its smaller supplementary angle. Planarity is checked separately.
    """
    p = np.asarray(vertices)[faces]
    toward_previous = np.roll(p, 1, axis=1) - p
    toward_next = np.roll(p, -1, axis=1) - p
    normals = np.cross(toward_next, toward_previous)
    orientation = np.einsum("fci,fi->fc", normals, normals[:, 0])
    if np.any(orientation <= 0):
        raise GeometryError("Corner angles require convex, nondegenerate panels")
    return np.arctan2(
        np.linalg.norm(normals, axis=2),
        np.einsum("fci,fci->fc", toward_previous, toward_next),
    )


def flat_polygon_areas(vertices, faces):
    """Independent shoelace areas of cyclic polygons in the flat anchor plane."""
    if not np.all(np.isfinite(vertices)):
        raise GeometryError("Nonfinite flat polygon coordinates")
    scale = panel_distances(vertices, faces)[:, 4:].max()
    if np.max(np.abs(vertices[:, 2])) > TOLERANCE * scale:
        raise GeometryError("Polygon area cross-check requires the flat x/y plane")
    p = np.asarray(vertices)[faces, :2]
    p = p - p[:, :1]  # Local coordinates reduce cancellation in the shoelace sum.
    following = np.roll(p, -1, axis=1)
    return 0.5 * np.abs(np.sum(p[:, :, 0] * following[:, :, 1]
                               - p[:, :, 1] * following[:, :, 0], axis=1))
