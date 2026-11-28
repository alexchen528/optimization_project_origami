"""Area of a clipped union of convex panel projections in the anchor XY plane."""

import numpy as np


def target_bounds(nominal_vertices, size):
    xy = nominal_vertices[:, :2]
    center = (xy.min(axis=0) + xy.max(axis=0)) / 2
    half_size = np.asarray(size, dtype=np.float64) / 2
    return np.array([center - half_size, center + half_size])


def coverage_geometry(vertices, faces, bounds, *, pieces=False):
    """Integrate the union of vertical panel intervals inside the rectangle.

    Projected panel edges are affine in x. Panel vertices, edge intersections,
    and crossings of the target's horizontal sides partition x into slabs on
    which the ordered interval boundaries are affine. Midpoint integration
    on each slab gives the exact polygonal area in floating-point arithmetic.
    """
    low, high = bounds
    if len(faces) == 0:
        return (0.0, []) if pieces else 0.0
    panels = np.asarray(vertices)[faces, :2] - low
    width, height = high - low
    following = np.roll(panels, -1, axis=1)
    forward = panels[..., 0] <= following[..., 0]
    start = np.where(forward[..., None], panels, following).reshape(-1, 2)
    end = np.where(forward[..., None], following, panels).reshape(-1, 2)
    dx, dy = (end - start).T
    x0, y0 = start.T
    x1 = end[:, 0]
    # Vertical edges do not cross open slabs. At roundoff-sized horizontal
    # spans, the intervening area is below floating-point resolution.
    nonvertical = dx > 32 * np.finfo(float).eps * width
    slope = np.divide(dy, dx, out=np.zeros_like(dx), where=nonvertical)
    left = np.maximum(x0, 0)
    right = np.minimum(x1, width)
    active = nonvertical & (left < right)
    ids = np.flatnonzero(active)
    i, j = np.triu_indices(len(ids), 1)
    i, j = ids[i], ids[j]
    pair_left = np.maximum(left[i], left[j])
    pair_right = np.minimum(right[i], right[j])
    slope_gap = slope[i] - slope[j]
    intersects = (pair_left < pair_right) & (slope_gap != 0)
    i, j, pair_left, pair_right, slope_gap = (
        a[intersects] for a in (i, j, pair_left, pair_right, slope_gap)
    )
    dy_at_left = y0[j] + slope[j] * (pair_left - x0[j]) - (y0[i] + slope[i] * (pair_left - x0[i]))
    # Compare before dividing to avoid overflow for almost parallel edges.
    inside = (dy_at_left * np.sign(slope_gap) > 0) & (
        abs(dy_at_left) < abs(slope_gap) * (pair_right - pair_left))
    crossings = pair_left[inside] + dy_at_left[inside] / slope_gap[inside]
    horizontal = ids[slope[ids] != 0]
    offsets = np.array([0, height])[:, None] - y0[horizontal]
    slope_sign = np.sign(slope[horizontal])
    inside = ((offsets * slope_sign > abs(slope[horizontal]) * (left[horizontal] - x0[horizontal]))
              & (offsets * slope_sign < abs(slope[horizontal]) * (right[horizontal] - x0[horizontal])))
    horizontal = np.broadcast_to(horizontal, inside.shape)[inside]
    side_crossings = x0[horizontal] + offsets[inside] / slope[horizontal]
    breaks = np.unique(np.r_[0, width, left[ids], right[ids], crossings, side_crossings])
    # Ignore x breakpoints indistinguishable at the scale of the target.
    steps = np.diff(breaks)
    keep = steps > 32 * np.finfo(float).eps * width
    xa, xb = breaks[:-1][keep], breaks[1:][keep]

    def sections(x):
        valid = (x[:, None] > x0) & (x[:, None] < x1) & active
        y = y0 + slope * (x[:, None] - x0)
        n = len(faces)
        lo = np.where(valid, y, np.inf).reshape(-1, n, 4).min(axis=2).clip(0, height)
        hi = np.where(valid, y, -np.inf).reshape(-1, n, 4).max(axis=2).clip(0, height)
        hi = np.maximum(lo, hi)
        order = lo.argsort(axis=1, kind="stable")
        lo, hi = [np.take_along_axis(y, order, axis=1) for y in (lo, hi)]
        prev = np.column_stack([np.zeros(len(x)), np.maximum.accumulate(hi, axis=1)[:, :-1]])
        lo = np.maximum(lo, prev)
        return lo, np.maximum(lo, hi)

    lo, hi = sections((xa + xb) / 2)
    fraction = float(np.dot(xb - xa, (hi - lo).sum(axis=1)) / (width * height))
    if not pieces:
        return fraction
    # The same piece order applies throughout each slab. Extrapolate from
    # interior probes to avoid the undefined crossing convention on vertices.
    left_lo, left_hi = sections((3 * xa + xb) / 4)
    right_lo, right_hi = sections((xa + 3 * xb) / 4)
    qa, qb = np.nonzero(hi - lo > 0)
    trapezoids = []
    for ya, yb, i, j in zip(xa[qa], xb[qa], qa, qb):
        la, lb = (np.array([3 * left_lo[i, j] - right_lo[i, j], 3 * right_lo[i, j] - left_lo[i, j]]) / 2).clip(0, height)
        ha, hb = (np.array([3 * left_hi[i, j] - right_hi[i, j], 3 * right_hi[i, j] - left_hi[i, j]]) / 2).clip(0, height)
        trapezoids.append(np.array([[ya, la], [yb, lb], [yb, hb], [ya, ha]]) + low)
    return fraction, trapezoids
