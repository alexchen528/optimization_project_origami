"""Signed separating-axis margins for repair of disjoint-topology panel pairs."""

from dataclasses import dataclass
import math

import numpy as np

from .collisions import RELATIVE_TOLERANCE, ROUNDOFF_RELATIVE, SENSITIVITY_FACTOR
from .config import GeneralBoundary46Config

# The loose screen threshold times two leaves room for the solve tolerance.
CLEARANCE_RELATIVE = 2 * SENSITIVITY_FACTOR * RELATIVE_TOLERANCE
NORMALIZATION = 1000.


@dataclass(frozen=True)
class PanelSeparationConfig(GeneralBoundary46Config):
    separation_samples: tuple = ()

    def __post_init__(self):
        super().__post_init__()
        count = self.panel_rows * self.panel_columns
        if len(set(self.separation_samples)) != len(self.separation_samples) or any(
            not (0 <= gamma < math.pi and 0 <= i < j < count)
            for gamma, i, j in self.separation_samples
        ):
            raise ValueError("Use unique nonendpoint activations with ordered panel pairs")


def signed_separation(first, second):
    """Positive means a separating projection and negative means overlap."""
    p, q = np.asarray(first), np.asarray(second)
    edges = [np.roll(panel, -1, axis=0) - panel for panel in (p, q)]
    edges = [e / np.linalg.norm(e, axis=1)[:, None] for e in edges]
    n, m = [np.cross(e[0], e[1]) for e in edges]
    a, b = edges
    # Coplanar quads also need the in-plane edge normals.
    axes = np.vstack((n, m, np.cross(a[:, None], b[None, :]).reshape(-1, 3),
                      np.cross(n, a), np.cross(m, b)))
    lengths = np.linalg.norm(axes, axis=1)
    keep = lengths > ROUNDOFF_RELATIVE
    directions = axes[keep] / lengths[keep, None]
    origin = p[0]
    pa, qa = (p-origin) @ directions.T, (q-origin) @ directions.T
    gaps = np.maximum(qa.min(axis=0)-pa.max(axis=0), pa.min(axis=0)-qa.max(axis=0))
    return float(gaps.max())


def repair_margins(model, samples):
    """Compute model-length margins and dimensionless solve inequalities."""
    flat = model.flat_vertices
    diameter = float(np.linalg.norm(flat[:, None] - flat[None, :], axis=2).max())
    states, margins = {}, {}
    for gamma, i, j in samples:
        first, second = model.faces[[i, j]]
        if np.intersect1d(first, second).size:
            raise ValueError("Repair targets must have no common mesh vertex")
        if gamma not in states:
            states[gamma] = model.fold(gamma)
        v = states[gamma]
        name = f"separation_{i}_{j}_at_{float(gamma).hex()}"
        margins[name] = signed_separation(v[first], v[second]) - CLEARANCE_RELATIVE * diameter
    return margins, {k: NORMALIZATION*v/diameter for k, v in margins.items()}
