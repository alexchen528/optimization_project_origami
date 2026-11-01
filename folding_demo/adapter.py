"""Small adapter to Alon Sardas's unmodified, pinned RFFQMOrigami core."""

from pathlib import Path
import sys

import numpy as np

from .geometry import reference_frame

UPSTREAM_COMMIT = "9a9566f0fb0f636c02ac07138a07fa027c78a133"
VENDOR_ROOT = Path(__file__).resolve().parents[1] / "third_party" / "RFFQMOrigami"
# Upstream uses absolute `origami` imports. Prefer this checkout's exact snapshot.
sys.path.insert(0, str(VENDOR_ROOT))
from origami.marchingalgorithm import MarchingAlgorithm, create_miura_angles
from origami.quadranglearray import QuadrangleArray
from origami.RFFQMOrigami import RFFQM


class MiuraDemo:
    """Fixed 4x4 panels, unit crease lengths, sector angle pi/3, sigma=-1.

    gamma is the upstream activation parameter (radians), not a common dihedral
    angle for all creases. The last panel stays fixed under uncentered folding.
    """

    def __init__(self):
        lengths = np.ones(4)
        with np.errstate(invalid="raise", divide="raise", over="raise"):
            marching = MarchingAlgorithm(
                *create_miura_angles(lengths, lengths, np.pi / 3)
            )
            dots, indexes = marching.create_dots(lengths, lengths)
            # Marching has 5x5 vertex sigmas; folding requires a padded 6x6 array.
            # Only interior entries are used by folding; retain marching's values.
            sigmas = np.full((6, 6), -1.0)
            sigmas[:5, :5] = marching.sigmas
            self._engine = RFFQM(QuadrangleArray(dots, 5, 5), sigmas=sigmas)
        self.faces = np.array([
            [indexes[r, c], indexes[r, c + 1],
             indexes[r + 1, c + 1], indexes[r + 1, c]]
            for r in range(4) for c in range(4)
        ])
        raw_flat = self._engine.initial_dots.dots.T
        self.origin, self.basis = reference_frame(raw_flat, self.faces[-1])
        self.flat_vertices = (raw_flat - self.origin) @ self.basis

    def fold(self, gamma):
        if not np.isfinite(gamma) or not 0 <= gamma <= np.pi:
            raise ValueError("gamma must be finite and in [0, pi]")
        with np.errstate(invalid="raise", divide="raise", over="raise"):
            raw = self._engine.set_gamma(float(gamma), should_center=False).dots.T
        if not np.all(np.isfinite(raw)):
            raise ValueError("Upstream returned nonfinite coordinates")
        vertices = (raw - self.origin) @ self.basis
        if not np.allclose(vertices[self.faces[-1]],
                           self.flat_vertices[self.faces[-1]], rtol=0, atol=1e-12):
            raise ValueError("The declared anchor panel moved")
        return vertices.copy()
