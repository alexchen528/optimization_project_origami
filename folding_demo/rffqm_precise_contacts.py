"""Independent line/half-space clipping for flagged precise panel states."""

from collections import Counter
from itertools import pairwise

import mpmath as mp
import numpy as np

from .collisions import COLLISION_TYPES
from .geometry import GeometryError
from .rffqm_precision import PRECISIONS, cross, dot, norm, unit
from .screen_collisions import RECHECK_OFFSET


ALLOWED = {"disjoint", "allowed_shared_edge", "allowed_shared_vertex", "allowed_endpoint_stacking"}


def edge_planes(panel, normal):
    cycle = list(pairwise([*panel, panel[0]]))
    return [(a, unit(cross(normal, b-a))) for a, b in cycle]


def shared_features(a, b):
    vertex_ids = sorted(set(a) & set(b))
    edges_a, edges_b = ({tuple(sorted(e)) for e in pairwise([*ids, ids[0]])} for ids in (a, b))
    return vertex_ids, edges_a & edges_b


def segment_distance(p, a, b):
    d = b-a
    t = min(1, max(0, dot(p-a, d)/dot(d, d)))
    return norm(p-a-t*d)


def classify_contact(points, vertices, shared, eps):
    ids, edges = shared
    for i, j in sorted(edges):
        if all(segment_distance(p, vertices[i], vertices[j]) <= eps for p in points):
            return "allowed_shared_edge"
    for i in ids:
        if all(norm(p-vertices[i]) <= eps for p in points):
            return "allowed_shared_vertex"
    spread = max(norm(p-q) for p in points for q in points)
    return "unexpected_edge_contact" if spread > eps else "unexpected_point_contact"


def polygon_intersection(panel, planes, eps):
    polygon = panel
    for base, inward in planes:
        if not polygon:
            break
        clipped = []
        for a, b in pairwise([polygon[-1], *polygon]):
            da, db = dot(a-base, inward), dot(b-base, inward)
            da, db = (0 if abs(d) <= eps else d for d in (da, db))
            if (da < 0) != (db < 0):
                clipped.append(a+(b-a)*(da/(da-db)))
            if db >= 0:
                clipped.append(b)
        polygon = clipped
    return polygon


def precise_pair(vertices, face_a, face_b, gamma, scale, epsilon):
    """Intersect a single pair, keeping a precision-scaled uncertainty band."""
    eps = epsilon*scale
    a, b = [[vertices[i] for i in face] for face in (face_a, face_b)]
    shared = shared_features(face_a, face_b)
    n, m = [unit(cross(p[1]-p[0], p[3]-p[0])) for p in (a, b)]
    d = cross(n, m)
    sine = norm(d)
    planes_a, planes_b = edge_planes(a, n), edge_planes(b, m)
    if sine <= epsilon:
        separation = abs(dot(b[0]-a[0], n))
        if separation > eps:
            return {"classification": "disjoint", "plane_gap": float(separation)}
        polygon = polygon_intersection(a, planes_b, eps)
        if not polygon:
            return {"classification": "disjoint"}
        area = abs(sum(dot(cross(x-polygon[0], y-polygon[0]), n)
                       for x, y in pairwise([*polygon, polygon[0]])))/2
        if area > eps*scale:
            kind = "allowed_endpoint_stacking" if gamma == np.pi else "coplanar_overlap"
        else:
            kind = classify_contact(polygon, vertices, shared, eps)
        return {"classification": kind, "overlap_area": float(area)}
    direction = d/sine
    center = a[0]+cross(direction, n)*(dot(m, b[0]-a[0])/sine)
    lower, upper = -mp.inf, mp.inf
    for base, inward in planes_a+planes_b:
        slope, offset = dot(direction, inward), dot(center-base, inward)
        if abs(slope) <= epsilon:
            if offset < -eps:
                return {"classification": "disjoint", "half_space_gap": float(-offset)}
            continue
        position = -offset/slope
        if slope > 0:
            lower = max(lower, position)
        else:
            upper = min(upper, position)
    if not (mp.isfinite(lower) and mp.isfinite(upper)):
        return {"classification": "inconclusive", "reason": "Could not bound the common plane line"}
    length = upper-lower
    if length < -eps:
        return {"classification": "disjoint", "section_gap": float(-length)}
    points = [center+t*direction for t in (lower, upper)]
    kind = classify_contact(points, vertices, shared, eps)
    interior = min(dot((points[0]+points[1])/2-base, inward) for base, inward in planes_a+planes_b)
    if kind not in ALLOWED:
        if length > eps and interior > eps:
            kind = "interior_crossing"
        elif length < 0 or interior < -eps:
            kind = "inconclusive"
    return {"classification": kind, "section_length": float(max(length, 0)),
            "interior_margin": float(interior)}


def compare_pair(meshes, gamma, i, j, cache):
    records = []
    for model in meshes:
        with mp.workdps(model.digits):
            key = (model.digits, gamma)
            if key not in cache:
                try:
                    cache[key] = model.fold(gamma)[0]
                except GeometryError as error:
                    cache[key] = str(error)
            folded = cache[key]
            record = ({"classification": "inconclusive", "reason": folded} if isinstance(folded, str)
                      else precise_pair(folded, model.faces[i], model.faces[j], gamma, model.scale, model.epsilon))
            records.append({"digits": model.digits, **record})
    classes = {r["classification"] for r in records}
    return {"gamma_radians": gamma, "gamma_degrees": float(np.rad2deg(gamma)), "panel_ids": [i, j],
            "classification": records[0]["classification"] if len(classes) == 1 else "inconclusive",
            "precision_checks": records}


def adjudicate(meshes, screen, cache):
    """Clear a flag only when both precisions agree at it and all nearby samples."""
    protected = [e for e in screen["flagged_events"] if e["classification"] != "inconclusive"]
    if screen.get("has_confirmed_collision") or screen.get("has_unexpected_contact") or protected:
        collision = screen.get("has_confirmed_collision") or any(e["classification"] in COLLISION_TYPES for e in protected)
        return {"passed": False, "status": "collision_detected" if collision else "unexpected_contact_detected",
                "complete": False, "events": [], "reason": "A confirmed crossing or unexpected contact cannot be cleared"}
    if tuple(m.digits for m in meshes) != PRECISIONS:
        return {"passed": False, "status": "inconclusive", "complete": False, "events": [],
                "reason": "Both prescribed independent precision levels are required"}
    events = []
    for event in screen["flagged_events"]:
        i, j = event["panel_ids"]
        gamma = event["gamma_radians"]
        probes = [gamma, *[g for g in (gamma-RECHECK_OFFSET, gamma+RECHECK_OFFSET) if 0 <= g <= np.pi]]
        checks = [compare_pair(meshes, t, i, j, cache) for t in probes]
        events.append({"gamma_radians": gamma, "gamma_degrees": event["gamma_degrees"], "panel_ids": [i, j],
                       "original_classification": event["classification"], "original_reason": event.get("reason"),
                       "original_tolerance_classes": event.get("classifications_at_tolerances"),
                       "independent_checks": checks})
    base = Counter(e["independent_checks"][0]["classification"] for e in events)
    all_checks = Counter(c["classification"] for e in events for c in e["independent_checks"])
    complete = not (screen["fold_or_geometry_failures"] or screen["nearby_rechecks"]["fold_failures"])
    if any(all_checks[k] for k in COLLISION_TYPES):
        status = "collision_detected"
    elif not complete or all_checks["inconclusive"]:
        status = "inconclusive"
    elif any(all_checks[k] for k in ("unexpected_edge_contact", "unexpected_point_contact")):
        status = "unexpected_contact_detected"
    else:
        status = "no_flagged_events_at_sampled_states"
    return {"passed": status == "no_flagged_events_at_sampled_states", "status": status,
            "counts_at_primary_flags": dict(base), "counts_including_nearby": dict(all_checks),
            "complete": complete, "events": events}
