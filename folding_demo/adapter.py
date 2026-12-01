"""Small adapter to Alon Sardas's unmodified, pinned RFFQMOrigami core."""

from pathlib import Path
import sys

import numpy as np

from .geometry import GeometryError, reference_frame, validate_panel_layout

UPSTREAM_COMMIT = "9a9566f0fb0f636c02ac07138a07fa027c78a133"
VENDOR_ROOT = Path(__file__).resolve().parents[1] / "third_party" / "RFFQMOrigami"
# Upstream uses absolute `origami` imports. Prefer this checkout's exact snapshot.
sys.path.insert(0, str(VENDOR_ROOT))
from origami.marchingalgorithm import IncompatibleError, MarchingAlgorithm, create_miura_angles
from origami.quadranglearray import QuadrangleArray
from origami.RFFQMOrigami import RFFQM


def _stable_gamma2(sigma, omega, alpha, beta):
    """Same Eq. 10/branch as upstream, avoiding arccos cancellation near 0/pi.

    Write its cosine ratio as (C-D*t²)/(C+D*t²), t=tan(omega/2),
    C=cos(alpha-beta)-sigma, D=cos(alpha+beta)-sigma. Half-angle
    identities give sqrt(abs(C/2)), sqrt(abs(D/2)) without subtraction.
    atan2 retains small angles and evaluates the exact endpoints directly.
    """
    trig = np.cos if sigma == -1 else np.sin
    numerator = abs(trig((alpha + beta) / 2))
    denominator = abs(trig((alpha - beta) / 2))
    sign = np.sign((sigma * np.cos(beta) - np.cos(alpha)) * omega)
    return sign * 2 * np.arctan2(
        numerator * np.sin(abs(omega) / 2),
        denominator * np.cos(omega / 2),
    )


class _StableMiuraRFFQM(RFFQM):
    """Keep upstream marching/rotations; adapt only crease-angle arithmetic."""

    @staticmethod
    def _calc_angles_right(alpha, beta, sigma, gamma_1):
        gamma_3 = gamma_1
        gamma_1 = -sigma * gamma_3
        gamma_2 = _stable_gamma2(sigma, gamma_1, alpha, beta)
        return gamma_1, gamma_2, gamma_3, sigma * gamma_2

    @staticmethod
    def _calc_angles_up(alpha, beta, sigma, gamma_2):
        gamma_4 = gamma_2
        gamma_2 = sigma * gamma_4
        gamma_1 = _stable_gamma2(-sigma, gamma_2, alpha, np.pi - beta)
        return gamma_1, gamma_2, -sigma * gamma_1, gamma_4


def miura_boundaries(a, b, alpha, delta, delta2, s, t, panel_rows, panel_columns, *,
                     left_lengths=None, bottom_lengths=None, bottom_offsets=None, left_offsets=None):
    """Construct fresh lengths and angles in the pinned engine's boundary order."""
    lengths_left = np.full(panel_rows, a, dtype=np.float64)
    lengths_bottom = np.full(panel_columns, b, dtype=np.float64)
    if t != 0:
        lengths_bottom = b * np.array([1 + t, 1 + t, 1 - t, 1 - t])
    if left_lengths is not None:
        lengths_left = np.array(left_lengths, dtype=np.float64)
    if bottom_lengths is not None:
        lengths_bottom = np.array(bottom_lengths, dtype=np.float64)
    for lengths, count in ((lengths_left, panel_rows), (lengths_bottom, panel_columns)):
        if lengths.shape != (count,) or not np.all(np.isfinite(lengths)) or np.any(lengths <= 0):
            raise GeometryError("Require one finite positive length per boundary segment")
    angles_left, angles_bottom = create_miura_angles(lengths_left, lengths_bottom, alpha)
    if bottom_offsets is not None:
        if any((delta, delta2, s)):
            raise GeometryError("Choose legacy or direct bottom angle adjustments")
        # angles_bottom omits the shared (0, 0) corner.
        angles_bottom[:, :panel_columns - 1] += sector_offsets(bottom_offsets, panel_columns - 1)
    elif s == 0:
        angles_bottom[:, 1] += delta
    else:
        angles_bottom[:, 1] += (delta + s, delta - s)
    if delta2 != 0:
        angles_bottom[:, 2] += delta2
    if left_offsets is not None:
        # angles_left includes the shared corner at index 0.
        angles_left[:, 1:panel_rows] += sector_offsets(left_offsets, panel_rows - 1)
    return lengths_left, lengths_bottom, angles_left, angles_bottom


def sector_offsets(offsets, count):
    values = np.asarray(offsets, dtype=np.float64)
    if values.shape != (count, 2) or not np.all(np.isfinite(values)):
        raise GeometryError("Require one finite pair of sector offsets per non-corner boundary vertex")
    return values.T


class MiuraDemo:
    """Rectangular Miura mesh with optional boundary angle and length controls.

    delta=0 reproduces the original uniform geometry and demo defaults.
    gamma is the upstream activation parameter (radians), not a common dihedral
    angle for all creases. The last panel stays fixed under uncentered folding.
    """

    def __init__(self, a=1.0, b=1.0, alpha=np.pi / 3, delta=0.0, delta2=0.0, *,
                 s=0.0, t=0.0, panel_rows=4, panel_columns=4, left_lengths=None, bottom_lengths=None,
                 bottom_offsets=None, left_offsets=None):
        validate_panel_layout(panel_rows, panel_columns)
        self.panel_rows, self.panel_columns = panel_rows, panel_columns
        vertex_rows, vertex_columns = panel_rows + 1, panel_columns + 1
        parameters = np.asarray([a, b, alpha, delta, delta2, s, t], dtype=np.float64)
        if not np.all(np.isfinite(parameters)) or a <= 0 or b <= 0 or not 0 < alpha < np.pi / 2:
            raise GeometryError("Require finite a, b > 0 and 0 < alpha < pi/2")
        if delta2 != 0 and panel_columns < 3:
            raise GeometryError("The second adjustment requires at least three bottom columns")
        if t != 0 and (panel_columns != 4 or abs(t) >= 1):
            raise GeometryError("Length redistribution requires four positive bottom lengths")
        if t != 0 and bottom_lengths is not None:
            raise GeometryError("Choose redistribution or direct bottom lengths")
        self.a, self.b, self.alpha, self.delta, self.delta2, self.s, self.t = parameters
        self.has_independent_lengths = left_lengths is not None or bottom_lengths is not None
        self.has_sector_offsets = bottom_offsets is not None or left_offsets is not None
        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                lengths_left, lengths_bottom, angles_left, angles_bottom = miura_boundaries(
                    a, b, alpha, delta, delta2, s, t, panel_rows, panel_columns,
                    left_lengths=left_lengths, bottom_lengths=bottom_lengths,
                    bottom_offsets=bottom_offsets, left_offsets=left_offsets
                )
                self.left_lengths = tuple(map(float, lengths_left))
                self.bottom_lengths = tuple(map(float, lengths_bottom))
                if np.any((angles_bottom <= 0) | (angles_bottom >= np.pi)):
                    raise GeometryError("Bottom sector angles must lie strictly between 0 and pi")
                if np.any((angles_left <= 0) | (angles_left >= np.pi)):
                    raise GeometryError("Left sector angles must lie strictly between 0 and pi")
                marching = MarchingAlgorithm(angles_left, angles_bottom)
                if not np.all(marching.sigmas[1:-1, 1:-1] == -1):
                    raise GeometryError("Marching changed the prescribed Miura branch")
                dots, indexes = marching.create_dots(lengths_left, lengths_bottom)
                # Marching uses vertex dimensions; folding pads each by one.
                # Only interior entries are used; retain marching's values.
                sigmas = np.full((vertex_rows + 1, vertex_columns + 1), -1.0)
                sigmas[:vertex_rows, :vertex_columns] = marching.sigmas
                self._engine = _StableMiuraRFFQM(
                    QuadrangleArray(dots, vertex_rows, vertex_columns), sigmas=sigmas
                )
        except (IncompatibleError, FloatingPointError) as error:
            raise GeometryError(f"Seed construction: {error}") from error
        self.faces = np.array([
            [indexes[r, c], indexes[r, c + 1],
             indexes[r + 1, c + 1], indexes[r + 1, c]]
            for r in range(panel_rows) for c in range(panel_columns)
        ])
        raw_flat = self._engine.initial_dots.dots.T
        self.origin, self.basis = reference_frame(raw_flat, self.faces[-1])
        self.flat_vertices = (raw_flat - self.origin) @ self.basis

    def fold(self, gamma):
        if not np.isfinite(gamma) or not 0 <= gamma <= np.pi:
            raise ValueError("gamma must be finite and in [0, pi]")
        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                raw = self._engine.set_gamma(float(gamma), should_center=False).dots.T
        except FloatingPointError as error:
            raise GeometryError(f"Folding at gamma={gamma!r}: {error}") from error
        if not np.all(np.isfinite(raw)):
            raise GeometryError("Upstream returned nonfinite coordinates")
        vertices = (raw - self.origin) @ self.basis
        if not np.allclose(vertices[self.faces[-1]],
                           self.flat_vertices[self.faces[-1]], rtol=0, atol=1e-12):
            raise GeometryError("The declared anchor panel moved")
        return vertices.copy()
