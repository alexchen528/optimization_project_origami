"""All settings for the uniform-Miura baseline; calculations use radians/units."""

from dataclasses import asdict, dataclass
import math

from .geometry import TOLERANCE


@dataclass(frozen=True)
class UniformMiuraConfig:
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

    def __post_init__(self):
        if len(self.initial) != 3 or len(self.bounds) != 3:
            raise ValueError("Expected three variables: a, b, alpha")
        if any(not math.isfinite(x) for x in self.initial):
            raise ValueError("Initial parameters must be finite")
        if any(not (math.isfinite(lo) and math.isfinite(hi) and lo < hi)
               for lo, hi in self.bounds):
            raise ValueError("Bounds must be finite, strictly increasing pairs")
        if self.bounds[0][0] <= 0 or self.bounds[1][0] <= 0 or not (
            0 < self.bounds[2][0] < self.bounds[2][1] < math.pi / 2
        ):
            raise ValueError("Keep positive lengths and sector angles below pi/2")
        if self.maxiter < 1 or any(not math.isfinite(x) or x <= 0 for x in (
            self.ftol, self.eps, self.feasibility_tolerance, self.min_width,
            self.min_length, self.max_material_area, self.centimeters_per_unit,
        )):
            raise ValueError("Requirements, units, tolerances and maxiter must be positive")
        if self.deployed_gamma != math.pi / 2 or self.folded_gamma != math.pi:
            raise ValueError("This baseline requires gamma=pi/2 and exactly pi")

    def to_dict(self):
        return {
            **asdict(self), "geometry_tolerance": TOLERANCE,
            "variable_order": ["a", "b", "alpha_radians"],
            "panel_rows": 4, "panel_columns": 4, "sigma_branch": -1,
            "square_centimeters_per_area_unit": self.centimeters_per_unit**2,
            "objective": "folded enclosing rectangle / initial folded enclosing rectangle",
            "bound_normalization": "distance from bound / (upper - lower)",
            "gamma_meaning": "engine activation parameter, not a common crease dihedral",
            "frame_rule": "flat panel (3,3): origin corner 0; x along 0->1; y toward 3, orthogonalized; z=x cross y",
            "footprint_meaning": "enclosing x/y rectangle in candidate's fixed anchor frame, including empty space",
        }
