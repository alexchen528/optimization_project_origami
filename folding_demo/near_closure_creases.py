"""Measure crease rotations and predict them from a flat Miura pattern."""

from collections import deque
from dataclasses import dataclass

import numpy as np

from .geometry import GeometryError, TOLERANCE


@dataclass(frozen=True)
class Crease:
    vertices: tuple[int, int]
    right_face: int
    left_face: int

    @property
    def id(self):
        return f"{self.vertices[0]}-{self.vertices[1]}"


def interior_creases(faces):
    """Identify hinges by mesh IDs, with right/left relative to the sorted edge."""
    sides = {}
    for panel_id, face in enumerate(faces.tolist()):
        for start, end in zip(face, face[1:] + face[:1]):
            edge = tuple(sorted((start, end)))
            sides.setdefault(edge, {})[start < end] = panel_id
    return [Crease(edge, adjacent[False], adjacent[True])
            for edge, adjacent in sorted(sides.items()) if len(adjacent) == 2]


def measure_rotations(vertices, faces, creases):
    """Return signed fold and unsigned rotation remaining, both in radians."""
    panels = vertices[faces]
    normals = np.cross(panels[:, 1] - panels[:, 0], panels[:, 3] - panels[:, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    right = normals[[c.right_face for c in creases]]
    left = normals[[c.left_face for c in creases]]
    edge = vertices[np.array([c.vertices for c in creases])]
    axis = edge[:, 1] - edge[:, 0]
    axis /= np.linalg.norm(axis, axis=1)[:, None]
    sine = np.einsum("ij,ij->i", axis, np.cross(right, left))
    cosine = np.einsum("ij,ij->i", right, left)
    return np.arctan2(sine, cosine), np.arctan2(abs(sine), -cosine)


def flat_multiplier_graph(flat, creases, rows, columns):
    """Evans half-angle ratios on the prescribed Miura branch (sigma=-1)."""
    stride = columns + 1
    by_edge = {c.vertices: i for i, c in enumerate(creases)}
    graph = [[] for _ in creases]
    sector_error = 0.0
    for r in range(1, rows):
        for c in range(1, columns):
            center = r * stride + c
            neighbors = center + np.array([1, stride, -1, -stride])  # E, N, W, S
            rays = flat[neighbors, :2] - flat[center, :2]
            following = np.roll(rays, -1, axis=0)
            cross = rays[:, 0] * following[:, 1] - rays[:, 1] * following[:, 0]
            sectors = np.arctan2(cross, np.einsum("ij,ij->i", rays, following))
            error = np.max(abs(sectors[:2] + sectors[2:] - np.pi))
            if min(sectors) <= 0 or error > TOLERANCE:
                raise GeometryError("Expected counterclockwise, flat-foldable degree-four vertex")
            sector_error = max(sector_error, float(error))
            alpha, beta = sectors[:2]
            # Evans Eq. 2.5 with N as minor crease 1 and W as major crease 2.
            # Substitute the opposite sector pi-alpha, then invert for N/W.
            north_over_west = -np.cos((alpha + beta) / 2) / np.cos((alpha - beta) / 2)
            if abs(north_over_west) <= TOLERANCE:
                raise GeometryError("Degenerate Miura half-angle multiplier")
            east, *others = [by_edge[tuple(sorted((center, int(n))))] for n in neighbors]
            for other, factor in zip(others, (north_over_west, 1.0, -north_over_west)):
                graph[east].append((other, factor, center))
                graph[other].append((east, 1 / factor, center))
    # RFFQM.set_gamma seeds gamma_3 at (1,1), the edge from (1,0) to (1,1).
    return graph, by_edge[(stride, stride + 1)], sector_error


def propagate_multipliers(graph, seed):
    """Find signed ratios to the input, then check every alternate path edge."""
    multipliers = np.full(len(graph), np.nan)
    multipliers[seed] = 1
    pending = deque([seed])
    while pending:
        crease = pending.popleft()
        for other, factor, _ in graph[crease]:
            if np.isnan(multipliers[other]):
                multipliers[other] = factor * multipliers[crease]
                pending.append(other)
    if not np.all(np.isfinite(multipliers)):
        raise GeometryError("The input hinge did not reach all interior creases")
    errors = [(float(abs(factor * multipliers[i] / multipliers[j] - 1)), i, j, vertex)
              for i, edges in enumerate(graph) for j, factor, vertex in edges]
    return multipliers, errors


def predict_rotations(gamma, multipliers):
    """The signed input fold is -gamma in the right-to-left normal convention."""
    sine = abs(multipliers) * np.sin(gamma / 2)
    cosine = np.cos(gamma / 2)
    fold = -np.sign(multipliers) * 2 * np.arctan2(sine, cosine)
    residual = 2 * np.arctan2(cosine, sine)
    return fold, residual
