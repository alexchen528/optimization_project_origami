"""All settings for the uniform-Miura baseline; calculations use radians/units."""

from dataclasses import asdict, dataclass
import math
from typing import ClassVar

from .geometry import TOLERANCE, validate_panel_layout
from .adapter import BOUNDARY_ANGLE_GUARD, BOUNDARY_VERTICES, boundary_vertices

LEFT_LENGTHS = tuple(f"left_{i}" for i in range(4))
BOTTOM_LENGTHS = tuple(f"bottom_{i}" for i in range(4))
BOTTOM_OFFSETS = tuple(f"bottom_offset_{i}_{sector}" for i in range(1, 4) for sector in ("alpha", "beta"))
LEFT_OFFSETS = tuple(f"left_offset_{i}_{sector}" for i in range(1, 4) for sector in ("alpha", "beta"))
ABSOLUTE_SECTORS = tuple(f"sector_{r}_{c}_{part}" for r, c in BOUNDARY_VERTICES for part in ("alpha", "beta"))
ANGLE_VARIABLES = ("alpha", "delta", "delta2", "s", *BOTTOM_OFFSETS, *LEFT_OFFSETS, *ABSOLUTE_SECTORS)
HISTORICAL_SIGNS = (-1,) * 9


def general_boundary_names(rows, columns):
    return (*[f"left_{i}" for i in range(rows)], *[f"bottom_{i}" for i in range(columns)],
            *[f"sector_{r}_{c}_{part}" for r,c in boundary_vertices(rows, columns) for part in ("alpha", "beta")])


def angular_variable(name):
    return name in ANGLE_VARIABLES or name.startswith("sector_")


@dataclass(frozen=True)
class UniformMiuraConfig:
    variable_names: ClassVar[tuple] = ("a", "b", "alpha")
    design_family: ClassVar[str] = "uniform_miura"
    # Entries always follow (a: left boundary, b: bottom boundary, alpha).
    initial: tuple = (1.0, 1.0, math.pi / 3)
    bounds: tuple = ((0.5, 2.0), (0.5, 2.0), (math.radians(30), math.radians(80)))
    deployed_gamma: float = math.pi / 2
    folded_gamma: float = math.pi
    min_width: float = 4.0
    min_length: float = 3.0
    max_material_area: float = 16.0
    centimeters_per_unit: float = 10.0
    # SLSQP termination/differencing settings, NOT acceptance tolerances.
    maxiter: int = 200
    ftol: float = 1e-9
    eps: float = 1e-6
    feasibility_tolerance: float = 1e-6
    # Uniform parameter bounds imply these limits; sweeps can also enforce them
    # explicitly so both families supply the same measured panel inequalities.
    enforce_panel_limits: bool = False
    min_panel_edge: float = 0.5
    max_panel_edge: float = 2.0
    min_corner_angle: float = math.radians(30)
    max_corner_angle: float = math.radians(80)
    # Optional explicit activation grid; None preserves the single-state API.
    deployment_gammas: tuple | None = None
    panel_rows: int = 4
    panel_columns: int = 4
    coverage_target: tuple[float, float] | None = None
    min_coverage: float | None = None
    max_folded_footprint: float | None = None
    stowage_gammas: tuple[float, ...] | None = None
    max_stowage_height: float | None = None

    def __post_init__(self):
        validate_panel_layout(self.panel_rows, self.panel_columns)
        if self.coverage_target is not None and (
            len(self.coverage_target) != 2 or any(not math.isfinite(s) or s <= 0 for s in self.coverage_target)
            or self.deployment_gammas is None
        ):
            raise ValueError("Coverage requires a positive XY target and an explicit activation grid")
        if self.min_coverage is not None and (
            self.coverage_target is None or not 0 < self.min_coverage <= 1
        ):
            raise ValueError("Coverage threshold must be a fraction in (0, 1] with a target")
        if self.max_folded_footprint is not None and (
            not math.isfinite(self.max_folded_footprint) or self.max_folded_footprint <= 0
        ):
            raise ValueError("Folded footprint cap must be finite and positive")
        if self.stowage_gammas is not None or self.max_stowage_height is not None:
            angles = self.stowage_gammas
            height = self.max_stowage_height
            if (not angles or any(not math.isfinite(g) or not 0 <= g <= math.pi for g in angles)
                    or tuple(sorted(set(angles))) != tuple(angles)
                    or height is None or not math.isfinite(height) or height <= 0):
                raise ValueError("Stowage requires sorted, unique activations in [0, pi] and a positive height cap")
        if len(self.initial) != len(self.variable_names) or len(self.bounds) != len(self.variable_names):
            raise ValueError(f"Expected variables: {self.variable_names}")
        if any(not math.isfinite(x) for x in self.initial):
            raise ValueError("Initial parameters must be finite")
        if any(not (math.isfinite(lo) and math.isfinite(hi) and lo < hi)
               for lo, hi in self.bounds):
            raise ValueError("Bounds must be finite, strictly increasing pairs")
        bounds = dict(zip(self.variable_names, self.bounds))
        legacy_angle = bounds.get("alpha")
        if (any(bounds[name][0] <= 0 for name in ("a", "b", *LEFT_LENGTHS, *BOTTOM_LENGTHS) if name in bounds)
                or (legacy_angle is not None and not 0 < legacy_angle[0] < legacy_angle[1] < math.pi / 2)):
            raise ValueError("Keep positive lengths and sector angles below pi/2")
        if self.maxiter < 1 or any(not math.isfinite(x) or x <= 0 for x in (
            self.ftol, self.eps, self.feasibility_tolerance, self.min_width,
            self.min_length, self.max_material_area, self.centimeters_per_unit,
        )):
            raise ValueError("Requirements, units, tolerances and maxiter must be positive")
        if self.deployed_gamma != math.pi / 2 or self.folded_gamma != math.pi:
            raise ValueError("This baseline requires gamma=pi/2 and exactly pi")
        if not (0 < self.min_panel_edge < self.max_panel_edge < math.inf
                and 0 < self.min_corner_angle < self.max_corner_angle < math.pi / 2):
            raise ValueError("Require positive edge limits and acute corner-angle limits")
        if self.deployment_gammas is not None:
            angles = self.deployment_gammas
            if (not angles or any(not math.isfinite(g) or not 0 <= g <= math.pi for g in angles)
                    or tuple(sorted(set(angles))) != tuple(angles) or self.deployed_gamma not in angles):
                raise ValueError("Deployment activation grid must be sorted, unique, in [0,pi], and include pi/2")

    def to_dict(self):
        return {
            **{k: v for k, v in asdict(self).items()
               if k not in ("coverage_target", "min_coverage", "max_folded_footprint",
                            "stowage_gammas", "max_stowage_height") or v is not None},
            "geometry_tolerance": TOLERANCE,
            "design_family": self.design_family,
            "variable_order": [name + "_radians" if angular_variable(name) else name
                               for name in self.variable_names],
            "sigma_branch": -1,
            "square_centimeters_per_area_unit": self.centimeters_per_unit**2,
            "objective": "folded enclosing rectangle / initial folded enclosing rectangle",
            "bound_normalization": "distance from bound / (upper - lower)",
            "gamma_meaning": "engine activation parameter, not a common crease dihedral",
            "frame_rule": f"flat panel ({self.panel_rows - 1},{self.panel_columns - 1}): "
                          "origin corner 0; x along 0->1; y toward 3, orthogonalized; z=x cross y",
            "footprint_meaning": "enclosing x/y rectangle in candidate's fixed anchor frame, including empty space",
        }


@dataclass(frozen=True)
class NonuniformMiuraConfig(UniformMiuraConfig):
    """One controlled angle perturbation; the runner replaces initial with the
    saved uniform solver return + delta=0 before solving (never rounded).
    """

    variable_names: ClassVar[tuple] = ("a", "b", "alpha", "delta")
    design_family: ClassVar[str] = "nonuniform_miura"
    initial: tuple = (1.0, 1.0, math.pi / 3, 0.0)
    bounds: tuple = UniformMiuraConfig.bounds + ((math.radians(-5), math.radians(5)),)
    enforce_panel_limits: bool = True

    def to_dict(self):
        return {**super().to_dict(),
                "boundary_adjustment": "fresh angles_bottom[:, 1] += delta (both entries)",
                "feature_angle": "min(theta, pi-theta) at every flat panel corner",
                "feature_normalization": "value/minimum - 1 and 1 - value/maximum"}


@dataclass(frozen=True)
class TwoAdjustmentMiuraConfig(NonuniformMiuraConfig):
    """Two independent changes at adjacent bottom-boundary columns."""

    variable_names: ClassVar[tuple] = (*NonuniformMiuraConfig.variable_names, "delta2")
    design_family: ClassVar[str] = "two_adjustment_miura"
    initial: tuple = (*NonuniformMiuraConfig.initial, 0.0)
    bounds: tuple = UniformMiuraConfig.bounds + ((math.radians(-15), math.radians(15)),) * 2

    def to_dict(self):
        return {**super().to_dict(),
                "boundary_adjustment": "fresh angles_bottom[:, 1] += delta; angles_bottom[:, 2] += delta2"}


RFFQM_ANGLE_LIMIT = math.radians(15)
RFFQM_ANGLE_BOUNDS = (-RFFQM_ANGLE_LIMIT, RFFQM_ANGLE_LIMIT)


@dataclass(frozen=True)
class SplitAngleMiuraConfig(NonuniformMiuraConfig):
    variable_names: ClassVar[tuple] = (*NonuniformMiuraConfig.variable_names, "s")
    design_family: ClassVar[str] = "split_angle_miura"
    initial: tuple = (*NonuniformMiuraConfig.initial, 0.0)
    bounds: tuple = UniformMiuraConfig.bounds + (RFFQM_ANGLE_BOUNDS,) * 2

    def to_dict(self):
        return {**super().to_dict(),
                "boundary_adjustment": "angles_bottom[:, 1] += (delta+s, delta-s)",
                "maximum_total_offset_radians": RFFQM_ANGLE_LIMIT}


@dataclass(frozen=True)
class RedistributedLengthMiuraConfig(NonuniformMiuraConfig):
    variable_names: ClassVar[tuple] = (*NonuniformMiuraConfig.variable_names, "t")
    design_family: ClassVar[str] = "redistributed_length_miura"
    initial: tuple = (*NonuniformMiuraConfig.initial, 0.0)
    bounds: tuple = UniformMiuraConfig.bounds + (RFFQM_ANGLE_BOUNDS, (-0.25, 0.25))

    def to_dict(self):
        return {**super().to_dict(), "bottom_lengths": "b * [1+t, 1+t, 1-t, 1-t]"}


@dataclass(frozen=True)
class SplitRedistributedMiuraConfig(SplitAngleMiuraConfig):
    variable_names: ClassVar[tuple] = (*SplitAngleMiuraConfig.variable_names, "t")
    design_family: ClassVar[str] = "split_redistributed_miura"
    initial: tuple = (*SplitAngleMiuraConfig.initial, 0.0)
    bounds: tuple = (*SplitAngleMiuraConfig.bounds, RedistributedLengthMiuraConfig.bounds[-1])

    def to_dict(self):
        return {**super().to_dict(), "bottom_lengths": "b * [1+t, 1+t, 1-t, 1-t]"}


@dataclass(frozen=True)
class IndependentBottomMiuraConfig(SplitAngleMiuraConfig):
    variable_names: ClassVar[tuple] = ("a", *BOTTOM_LENGTHS, "alpha", "delta", "s")
    design_family: ClassVar[str] = "independent_bottom_miura"
    initial: tuple = (1.,) * 5 + (math.pi / 3, 0., 0.)
    bounds: tuple = ((0.5, 2.0),) * 5 + SplitAngleMiuraConfig.bounds[2:]
    max_side_deviation: float | None = None

    def __post_init__(self):
        super().__post_init__()
        if (self.panel_rows, self.panel_columns) != (4, 4):
            raise ValueError("Direct boundary length study requires a 4×4 mesh")
        if self.max_side_deviation is not None and not 0 < self.max_side_deviation < 1:
            raise ValueError("Side-mean deviation must be between zero and one")


@dataclass(frozen=True)
class IndependentBoundaryMiuraConfig(IndependentBottomMiuraConfig):
    variable_names: ClassVar[tuple] = (*LEFT_LENGTHS, *BOTTOM_LENGTHS, "alpha", "delta", "s")
    design_family: ClassVar[str] = "independent_boundary_miura"
    initial: tuple = (1.,) * 8 + IndependentBottomMiuraConfig.initial[5:]
    bounds: tuple = ((0.5, 2.0),) * 8 + SplitAngleMiuraConfig.bounds[2:]


@dataclass(frozen=True)
class BottomSectorMiuraConfig(IndependentBoundaryMiuraConfig):
    variable_names: ClassVar[tuple] = (*LEFT_LENGTHS, *BOTTOM_LENGTHS, "alpha", *BOTTOM_OFFSETS)
    design_family: ClassVar[str] = "bottom_sector_miura"
    initial: tuple = IndependentBoundaryMiuraConfig.initial[:9] + (0.,) * 6
    bounds: tuple = IndependentBoundaryMiuraConfig.bounds[:9] + (RFFQM_ANGLE_BOUNDS,) * 6

    def to_dict(self):
        report = super().to_dict()
        del report["maximum_total_offset_radians"]
        return {**report, "boundary_adjustment": "bottom (0,c) maps to angles_bottom[:,c-1], c=1,2,3",
                "maximum_sector_offset_radians": RFFQM_ANGLE_LIMIT}


@dataclass(frozen=True)
class BoundarySectorMiuraConfig(BottomSectorMiuraConfig):
    variable_names: ClassVar[tuple] = (*BottomSectorMiuraConfig.variable_names, *LEFT_OFFSETS)
    design_family: ClassVar[str] = "boundary_sector_miura"
    initial: tuple = BottomSectorMiuraConfig.initial + (0.,) * 6
    bounds: tuple = BottomSectorMiuraConfig.bounds + (RFFQM_ANGLE_BOUNDS,) * 6

    def to_dict(self):
        report = super().to_dict()
        report["boundary_adjustment"] += "; left (r,0) maps to angles_left[:,r], r=1,2,3"
        return report


@dataclass(frozen=True)
class GeneralBoundaryConfig(UniformMiuraConfig):
    variable_names: ClassVar[tuple] = (*LEFT_LENGTHS, *BOTTOM_LENGTHS, *ABSOLUTE_SECTORS)
    design_family: ClassVar[str] = "general_rffqm_boundary"
    initial: tuple = (1.,) * 8 + (math.pi / 3,) * 10 + (2*math.pi/3, 2*math.pi/3, math.pi/3, math.pi/3) * 2
    bounds: tuple = ((0.5, 2.),) * 8 + ((BOUNDARY_ANGLE_GUARD, math.pi - BOUNDARY_ANGLE_GUARD),) * 18
    enforce_panel_limits: bool = True
    boundary_signs: tuple[int, ...] = HISTORICAL_SIGNS
    interior_signs: tuple[int, ...] | None = None
    rotation_signs: tuple[int, ...] | None = None

    def __post_init__(self):
        super().__post_init__()
        r, c = self.panel_rows, self.panel_columns
        if self.variable_names != general_boundary_names(r, c):
            raise ValueError("General boundary variables must match the panel layout")
        for options, count in ((self.boundary_signs, r+c+1), (self.interior_signs, (r-1)*(c-1)),
                               (self.rotation_signs, r*(c-1)+(r-1)*c)):
            if options is not None and (len(options) != count or any(sign not in (-1, 1) for sign in options)):
                raise ValueError("Mode signatures must contain the prescribed number of ±1 signs")

    def to_dict(self):
        return {**super().to_dict(), "sigma_branch": self.interior_signs,
                "boundary_vertices": boundary_vertices(self.panel_rows, self.panel_columns),
                "boundary_angle_guard_radians": BOUNDARY_ANGLE_GUARD}


@dataclass(frozen=True)
class GeneralBoundary46Config(GeneralBoundaryConfig):
    panel_rows: int = 4
    panel_columns: int = 6
    variable_names: ClassVar[tuple] = general_boundary_names(panel_rows, panel_columns)
    initial: tuple = ((1.,) * (panel_rows+panel_columns) + (math.pi/3,) * (2*(panel_rows+1))
                      + (2*math.pi/3, 2*math.pi/3, math.pi/3, math.pi/3) * (panel_columns//2))
    bounds: tuple = (((.5, 2.),) * (panel_rows+panel_columns)
                     + ((BOUNDARY_ANGLE_GUARD, math.pi-BOUNDARY_ANGLE_GUARD),) * (2*(panel_rows+panel_columns+1)))
    boundary_signs: tuple[int, ...] = (-1,) * (panel_rows+panel_columns+1)
