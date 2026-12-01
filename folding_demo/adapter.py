"""Small adapter to Alon Sardas's unmodified, pinned RFFQMOrigami core."""

from pathlib import Path
import sys

import numpy as np

from .geometry import GeometryError, reference_frame, validate_panel_layout
from .near_closure_creases import interior_creases, measure_rotations

UPSTREAM_COMMIT = "9a9566f0fb0f636c02ac07138a07fa027c78a133"
VENDOR_ROOT = Path(__file__).resolve().parents[1] / "third_party" / "RFFQMOrigami"
# Upstream uses absolute `origami` imports. Prefer this checkout's exact snapshot.
sys.path.insert(0, str(VENDOR_ROOT))
from origami.marchingalgorithm import IncompatibleError, MarchingAlgorithm, create_miura_angles
from origami.quadranglearray import QuadrangleArray
from origami.RFFQMOrigami import RFFQM, calc_gamma2 as upstream_gamma2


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
                self.boundary_sectors = np.concatenate((angles_left.T, angles_bottom.T))
                if np.any((angles_bottom <= 0) | (angles_bottom >= np.pi)):
                    raise GeometryError("Bottom sector angles must lie strictly between 0 and pi")
                if np.any((angles_left <= 0) | (angles_left >= np.pi)):
                    raise GeometryError("Left sector angles must lie strictly between 0 and pi")
                marching = MarchingAlgorithm(angles_left, angles_bottom)
                if not np.all(marching.sigmas[1:-1, 1:-1] == -1):
                    raise GeometryError("Marching changed the prescribed Miura branch")
                self._build_from_march(marching, lengths_left, lengths_bottom)
        except (IncompatibleError, FloatingPointError) as error:
            raise GeometryError(f"Seed construction: {error}") from error

    def _build_from_march(self, marching, lengths_left, lengths_bottom):
        panel_rows, panel_columns = self.panel_rows, self.panel_columns
        rows, columns = panel_rows + 1, panel_columns + 1
        dots, indexes = marching.create_dots(lengths_left, lengths_bottom)
        # The engine allocates one extra row and column of signs.
        sigmas = np.full((rows + 1, columns + 1), -1.0)
        sigmas[:rows, :columns] = marching.sigmas
        self._engine = _StableMiuraRFFQM(QuadrangleArray(dots, rows, columns), sigmas=sigmas)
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


def boundary_vertices(rows, columns):
    """Left side includes the common corner, then the bottom without it."""
    return (*((r, 0) for r in range(rows + 1)), *((0, c) for c in range(1, columns + 1)))


def input_crease(columns):
    """Row-major mesh IDs for the physical input edge (1,0)–(1,1)."""
    return columns + 1, columns + 2


BOUNDARY_VERTICES = boundary_vertices(4, 4)
BOUNDARY_ANGLE_GUARD = 1e-6  # radians away from 0 and pi
CREASE_FACTOR_GUARD = 1e-8  # dimensionless near a zero half-angle numerator or denominator
INPUT_CREASE = input_crease(4)


def march_boundary(sectors, boundary_signs, *, panel_rows=4, panel_columns=4):
    """March (alpha, beta) pairs in left-then-bottom engine order."""
    boundary = boundary_vertices(panel_rows, panel_columns)
    count = len(boundary)
    angles = np.asarray(sectors, dtype=np.float64)
    signs = np.asarray(boundary_signs)
    if angles.shape != (count, 2) or not np.all(np.isfinite(angles)):
        raise GeometryError(f"Require {count} finite boundary sector pairs")
    if np.any((angles < BOUNDARY_ANGLE_GUARD) | (angles > np.pi - BOUNDARY_ANGLE_GUARD)):
        raise GeometryError("Absolute boundary angles cross the endpoint guard")
    if signs.shape != (count,) or not np.all(np.isin(signs, (-1, 1))):
        raise GeometryError("Require one ±1 sign per L-boundary vertex")
    # Interior and far-edge entries are filled by the marcher in dependency order.
    seed = np.zeros((panel_rows + 1, panel_columns + 1))
    seed[tuple(zip(*boundary))] = signs
    left_count = panel_rows + 1
    try:
        with np.errstate(invalid="raise", divide="raise", over="raise"):
            return MarchingAlgorithm(angles[:left_count].T.copy(), angles[left_count:].T.copy(), sigmas=seed)
    except (IncompatibleError, FloatingPointError) as error:
        raise GeometryError(f"Incompatible angle march: {error}") from error


class GeneralBoundaryRFFQM(MiuraDemo):
    """Rectangular absolute L-boundary mesh with march-determined interior signs."""

    def __init__(self, sectors, left_lengths, bottom_lengths, boundary_signs, *,
                 interior_signs=None, marched=None, panel_rows=4, panel_columns=4):
        validate_panel_layout(panel_rows, panel_columns)
        self.panel_rows, self.panel_columns = panel_rows, panel_columns
        self.input_crease = input_crease(panel_columns)
        self.has_independent_lengths = self.has_sector_offsets = True
        self.left_lengths = tuple(map(float, left_lengths))
        self.bottom_lengths = tuple(map(float, bottom_lengths))
        for lengths, count in ((self.left_lengths, panel_rows), (self.bottom_lengths, panel_columns)):
            if len(lengths) != count or not np.all(np.isfinite(lengths)) or min(lengths) <= 0:
                raise GeometryError(f"Require {count} finite positive segment lengths on this side")
        self.boundary_signs = tuple(map(int, boundary_signs))
        marching = (marched if marched is not None else march_boundary(
            sectors, boundary_signs, panel_rows=panel_rows, panel_columns=panel_columns))
        self.interior_signs = tuple(map(int, marching.sigmas[1:-1, 1:-1].ravel()))
        if interior_signs is not None and self.interior_signs != interior_signs:
            raise GeometryError("March produced a different interior mode")
        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                self._build_from_march(marching, np.asarray(self.left_lengths), np.asarray(self.bottom_lengths))
        except (IncompatibleError, FloatingPointError) as error:
            raise GeometryError(f"Incompatible mesh: {error}") from error
        for r in range(1, panel_rows):
            for c in range(1, panel_columns):
                alpha, beta = self._engine.angles[:, (panel_columns+1)*r+c]
                sigma = self._engine.sigmas[r, c]
                trig = np.cos if sigma == -1 else np.sin
                if min(abs(trig((alpha + beta) / 2)), abs(trig((alpha - beta) / 2))) < CREASE_FACTOR_GUARD:
                    raise GeometryError(f"Singular physical mode at vertex ({r},{c})")

    @classmethod
    def from_vector(cls, x, boundary_signs, *, panel_rows=4, panel_columns=4, **kwargs):
        lengths = panel_rows + panel_columns
        return cls(np.asarray(x[lengths:]).reshape(-1, 2), x[:panel_rows], x[panel_rows:lengths],
                   boundary_signs, panel_rows=panel_rows, panel_columns=panel_columns, **kwargs)

    def crease_signature(self, deployed):
        creases = interior_creases(self.faces)
        signed, _ = measure_rotations(deployed, self.faces, creases)
        return tuple(map(int, np.sign(signed)))

    def check_signed_motion(self):
        """Use panel normals to check the input and the signed interior laws."""
        creases = interior_creases(self.faces)
        by_edge = {c.vertices: j for j, c in enumerate(creases)}
        report = []
        for degrees in (45., 90., 135.):
            gamma = np.deg2rad(degrees)
            measured, _ = measure_rotations(self.fold(gamma), self.faces, creases)
            stride = self.panel_columns + 1
            error = abs(measured[by_edge[self.input_crease]] + gamma)
            for r in range(1, self.panel_rows):
                for c in range(1, self.panel_columns):
                    center = stride*r+c
                    right, up, west, down = [
                        by_edge[tuple(sorted((center, center + offset)))] for offset in (1, stride, -1, -stride)
                    ]
                    a, b = self._engine.angles[:, center]
                    expected = self._engine._calc_angles_right(a, b, self._engine.sigmas[r, c], -measured[west])
                    error = max(error, float(np.max(np.abs(measured[[right, up, west, down]] + expected))))
            if error > 1e-10:
                raise GeometryError(f"Signed crease law or input angle mismatch at {degrees:g}°: {error:g} rad")
            report.append({"gamma_degrees": degrees, "measured_input_radians": float(measured[by_edge[self.input_crease]]),
                           "max_signed_error_radians": float(error), "signed_rotations_radians": measured.tolist()})
        return {"input_edge_ids": self.input_crease, "crease_ids": [c.id for c in creases],
                "interior_signs": self.interior_signs, "samples": report}

    def upstream_roundoff_probe(self):
        """Locate ill-conditioned unmodified arccos calls on a common physical fold."""
        creases = interior_creases(self.faces)
        by_edge = {c.vertices: j for j, c in enumerate(creases)}
        upstream = RFFQM(self._engine.initial_dots.copy(), sigmas=self._engine.sigmas.copy())
        rows = []
        for gamma in (.15, .7, np.pi/2, 2.8):
            vertices = self.fold(gamma)
            measured, _ = measure_rotations(vertices, self.faces, creases)
            with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                raw = upstream.set_gamma(gamma, should_center=False).dots.T
                errors = []
                for r in range(1, self.panel_rows):
                    for c in range(1, self.panel_columns):
                        center = (self.panel_columns+1)*r+c
                        a, b = self._engine.angles[:, center]
                        sigma = self._engine.sigmas[r, c]
                        omega = -measured[by_edge[(center, center+1)]]
                        angle = upstream_gamma2(sigma, omega, a, b)
                        stable = _stable_gamma2(sigma, omega, a, b)
                        error = abs(angle-stable)
                        if np.isfinite(error):
                            errors.append((float(error), r, c, float(stable), float(abs(a-b))))
            delta = np.max(np.abs((raw-self.origin) @ self.basis - vertices))
            rows.append({"gamma_radians": gamma, "maximum_coordinate_difference": float(delta) if np.isfinite(delta) else None,
                         "largest_local_difference": max(errors, default=None)})
        return rows
