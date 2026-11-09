"""Sampled contact predicates for convex, planar, zero-thickness quadrilaterals.

No triangulation diagonals or blanket exclusions of neighboring panels. All
lengths below are compared with a tolerance scaled by the flat mesh diameter.
"""

import numpy as np

from .geometry import GeometryError

RELATIVE_TOLERANCE = 1e-9
SENSITIVITY_FACTOR = 10.0
ROUNDOFF_RELATIVE = 256 * np.finfo(np.float64).eps
FLAGGED_TYPES = {"interior_crossing", "coplanar_overlap", "unexpected_edge_contact",
                 "unexpected_point_contact", "inconclusive"}
COLLISION_TYPES = {"interior_crossing", "coplanar_overlap"}
EVENT_TYPES = ("disjoint", "allowed_shared_edge", "allowed_shared_vertex",
               "allowed_endpoint_stacking", "interior_crossing", "coplanar_overlap",
               "unexpected_edge_contact", "unexpected_point_contact", "inconclusive")


def _shared_features(face_a, face_b):
    ids = sorted(set(map(int, face_a)) & set(map(int, face_b)))
    edges_a = {tuple(sorted((int(i), int(j)))) for i, j in zip(face_a, np.roll(face_a, -1))}
    edges_b = {tuple(sorted((int(i), int(j)))) for i, j in zip(face_b, np.roll(face_b, -1))}
    edges = sorted(edges_a & edges_b)
    return ids, edges


def _contact(points, vertices, ids, edges, eps, scale):
    """Permit only contacts confined to common original vertices/creases."""
    points = np.asarray(points).reshape(-1, 3)
    roundoff = ROUNDOFF_RELATIVE * scale
    if ids:
        distances = np.linalg.norm(points[:, None] - vertices[ids], axis=2).min(axis=1)
        for i, j in edges:
            a, b = vertices[[i, j]]
            u = b - a
            t = np.clip((points - a) @ u / np.dot(u, u), 0, 1)
            distances = np.minimum(distances, np.linalg.norm(points - (a + t[:, None] * u), axis=1))
        if distances.max() <= roundoff:
            return "allowed_shared_edge" if edges else "allowed_shared_vertex"
        if distances.max() <= eps:
            return "inconclusive"
    span = np.linalg.norm(points[:, None] - points[None, :], axis=2).max()
    if roundoff < span <= eps:
        return "inconclusive"
    return "unexpected_edge_contact" if span > eps else "unexpected_point_contact"


def _normal(p):
    n = np.cross(p[1] - p[0], p[2] - p[0])
    length = np.linalg.norm(n)
    if not np.isfinite(length) or length <= 0:
        raise GeometryError("Collision predicate received a degenerate panel")
    return n / length


def _inside_distances(points, polygon, normal):
    edges = np.roll(polygon, -1, axis=0) - polygon
    inward = np.cross(normal, edges)
    inward /= np.linalg.norm(inward, axis=1)[:, None]
    return np.einsum("pki,ki->pk", points[:, None] - polygon, inward)


def _clip_polygon(subject, clipper, roundoff):
    """Sutherland-Hodgman clipping of convex CCW 2D polygons."""
    result = list(subject)
    for a, b in zip(clipper, np.roll(clipper, -1, axis=0)):
        edge = b - a
        inward = np.array([-edge[1], edge[0]]) / np.linalg.norm(edge)
        previous_polygon, result = result, []
        if not previous_polygon:
            break
        previous = previous_polygon[-1]
        d_previous = np.dot(previous - a, inward)
        for current in previous_polygon:
            d_current = np.dot(current - a, inward)
            if (d_current >= -roundoff) != (d_previous >= -roundoff):
                t = np.clip(d_previous / (d_previous - d_current), 0, 1)
                result.append(previous + t * (current - previous))
            if d_current >= -roundoff:
                result.append(current)
            previous, d_previous = current, d_current
    return np.asarray(result).reshape(-1, 2)


def _signed_area(p):
    if len(p) < 3:
        return 0.0
    q = p - p[0]
    return float(0.5 * np.sum(q[:, 0] * np.roll(q[:, 1], -1)
                              - q[:, 1] * np.roll(q[:, 0], -1)))


def _coplanar(p, q, normal, vertices, ids, edges, endpoint, eps, scale):
    x = (p[1] - p[0]) / np.linalg.norm(p[1] - p[0])
    basis = np.column_stack((x, np.cross(normal, x)))
    a, b = (p - p[0]) @ basis, (q - p[0]) @ basis
    if _signed_area(b) < 0:
        b = b[::-1]
    roundoff = ROUNDOFF_RELATIVE * scale
    clipped = _clip_polygon(a, b, roundoff)
    area = abs(_signed_area(clipped))
    area_tolerance = 4 * eps * scale
    if area > area_tolerance:
        return {"classification": "allowed_endpoint_stacking" if endpoint else "coplanar_overlap",
                "overlap_area": area, "area_tolerance": area_tolerance,
                "contact_points": (clipped @ basis.T + p[0]).tolist()}
    # Include degenerate edge/vertex intersections, and detect near misses that
    # exact polygon clipping alone cannot distinguish reliably from contact.
    near_p = p[np.min(_inside_distances(p, q, _normal(q)), axis=1) >= -eps]
    near_q = q[np.min(_inside_distances(q, p, normal), axis=1) >= -eps]
    points = np.concatenate((clipped @ basis.T + p[0], near_p, near_q))
    if not len(points):
        return {"classification": "disjoint"}
    classification = _contact(points, vertices, ids, edges, eps, scale)
    if area > 0 and not classification.startswith("allowed_"):
        classification = "inconclusive"
    if (np.min(_inside_distances(points, p, normal)) < -roundoff
            or np.min(_inside_distances(points, q, _normal(q))) < -roundoff):
        classification = "inconclusive"
    return {"classification": classification, "overlap_area": area,
            "contact_points": points.tolist(), "reason": "zero/small-area coplanar contact"}


def _plane_section(p, distances, roundoff):
    points = []
    for i, j in zip(range(4), (1, 2, 3, 0)):
        if abs(distances[i]) <= roundoff:
            points.append(p[i])
        if distances[i] * distances[j] < 0:
            t = distances[i] / (distances[i] - distances[j])
            points.append(p[i] + t * (p[j] - p[i]))
    return np.asarray(points).reshape(-1, 3)


def _classify_once(vertices, face_a, face_b, ids, edges, endpoint, relative, scale):
    p, q = vertices[face_a], vertices[face_b]
    eps, roundoff = relative * scale, ROUNDOFF_RELATIVE * scale
    gap = np.maximum(p.min(axis=0), q.min(axis=0)) - np.minimum(p.max(axis=0), q.max(axis=0))
    if gap.max() > eps:
        return {"classification": "disjoint"}
    n, m = _normal(p), _normal(q)
    dp, dq = (p - q[0]) @ m, (q - p[0]) @ n
    if any(d.min() > eps or d.max() < -eps for d in (dp, dq)):
        return {"classification": "disjoint"}
    direction = np.cross(n, m)
    sine = np.linalg.norm(direction)
    plane_distance = max(np.abs(dp).max(), np.abs(dq).max())
    if sine <= relative:
        if plane_distance > eps:
            return {"classification": "disjoint"}
        if sine > ROUNDOFF_RELATIVE or plane_distance > roundoff:
            return {"classification": "inconclusive", "reason": "nearly coplanar within tolerance",
                    "normal_cross_norm": float(sine), "plane_distance": float(plane_distance)}
        return _coplanar(p, q, n, vertices, ids, edges, endpoint, eps, scale)
    for distances in (dp, dq):
        if distances.min() > roundoff or distances.max() < -roundoff:
            return {"classification": "inconclusive", "reason": "small positive panel-plane gap"}
    direction /= sine
    sections = [_plane_section(p, dp, roundoff), _plane_section(q, dq, roundoff)]
    if any(len(s) == 0 for s in sections):
        return {"classification": "inconclusive", "reason": "unresolved plane section"}
    intervals = [((s - p[0]) @ direction) for s in sections]
    low = max(t.min() for t in intervals)
    high = min(t.max() for t in intervals)
    if high < low - eps:
        return {"classification": "disjoint"}
    if high < low - roundoff:
        return {"classification": "inconclusive", "reason": "small gap between plane sections"}
    # Recover witnesses on the first section without solving nearly parallel
    # plane equations. Section endpoints come from actual polygon edges.
    s, t = sections[0], intervals[0]
    start = s[np.argmin(t)]
    points = np.array([start + (value - t.min()) * direction for value in (low, max(low, high))])
    classification = _contact(points, vertices, ids, edges, eps, scale)
    if classification.startswith("allowed_") or classification == "inconclusive":
        return {"classification": classification, "contact_points": points.tolist()}
    midpoint = points.mean(axis=0, keepdims=True)
    interior = min(_inside_distances(midpoint, p, n).min(), _inside_distances(midpoint, q, m).min())
    if high - low > eps and interior > eps:
        classification = "interior_crossing"
    elif roundoff < interior <= eps or interior < -roundoff:
        classification = "inconclusive"
    return {"classification": classification, "intersection_length": float(max(0, high - low)),
            "minimum_interior_margin": float(interior), "contact_points": points.tolist()}


def classify_panel_pair(vertices, face_a, face_b, gamma, scale, relative_tolerance=RELATIVE_TOLERANCE):
    """Return one event per pair; tolerance sensitivity makes ambiguity visible.

    scale is the *flat mesh* diameter, shared across states of a design. Positive
    area stacking is allowed only when gamma == pi, never via an isclose test.
    """
    vertices = np.asarray(vertices, dtype=np.float64)
    face_a, face_b = np.asarray(face_a), np.asarray(face_b)
    if not np.all(np.isfinite(vertices)) or not np.isfinite(scale) or scale <= 0:
        raise GeometryError("Collision predicate requires finite coordinates and a positive scale")
    ids, edges = _shared_features(face_a, face_b)
    p, q = vertices[face_a], vertices[face_b]
    gap = np.maximum(p.min(axis=0), q.min(axis=0)) - np.minimum(p.max(axis=0), q.max(axis=0))
    if gap.max() > SENSITIVITY_FACTOR * relative_tolerance * scale:
        return {"classification": "disjoint", "bounding_box_rejected": True}
    results = {
        label: _classify_once(vertices, face_a, face_b, ids, edges, gamma == np.pi,
                              relative_tolerance * factor, scale)
        for label, factor in (("tight", 1 / SENSITIVITY_FACTOR), ("nominal", 1),
                              ("loose", SENSITIVITY_FACTOR))
    }
    result = dict(results["nominal"])
    if len({r["classification"] for r in results.values()}) > 1:
        result.update(classification="inconclusive", reason="classification changes with tolerance")
    result.update(shared_vertex_ids=ids, shared_edge_vertex_ids=[list(e) for e in edges],
                  classifications_at_tolerances={k: r["classification"] for k, r in results.items()})
    return result
