"""Fixed last-panel-frame bounds over a sampled stowage interval."""

from dataclasses import dataclass
import math

import numpy as np

from .geometry import check_geometry
from .rffqm_panel_separation import PanelSeparationConfig

BOUND_TOLERANCE = 1e-9
ANGLE_TOLERANCE = 32*np.finfo(float).eps


@dataclass(frozen=True)
class FixedBoxConfig(PanelSeparationConfig):
    fixed_box_gammas: tuple[float, ...] = ()
    fixed_box_height_limit: float | None = None

    def __post_init__(self):
        super().__post_init__()
        angles = self.fixed_box_gammas
        if (not angles or tuple(sorted(set(angles))) != angles
                or any(not np.deg2rad(177.) <= g <= math.pi for g in angles)
                or angles[0] != np.deg2rad(177.) or angles[-1] != math.pi):
            raise ValueError("Fixed box samples must include 177° and exactly 180° in sorted order")
        limit = self.fixed_box_height_limit
        if limit is not None and (not math.isfinite(limit) or limit <= 0):
            raise ValueError("Fixed box height limit must be positive")


def box_bounds(vertices):
    """Take the extrema over both sample and vertex axes in one frame."""
    return vertices.min(axis=(0,1)), vertices.max(axis=(0,1))


def box_dimensions(model, gammas, *, folded=None, details=False):
    vertices = []
    for g in gammas:
        v = folded if g == math.pi and folded is not None else model.fold(g)
        if g != math.pi or folded is None:
            check_geometry(model.flat_vertices, v, model.faces)
        vertices.append(v)
    return box_from_vertices(np.asarray(vertices),gammas,model.faces,details=details)


def box_from_vertices(vertices, gammas, faces, *, details=False):
    """Measure prevalidated states expressed in the same anchor frame."""
    low, high = box_bounds(vertices)
    width, length, height = high-low
    box = {"lower":low.tolist(),"upper":high.tolist(),"width":float(width),
           "length":float(length),"height":float(height),"footprint":float(width*length)}
    if not details:
        return box
    box["states"] = [{"gamma_radians":float(g),"gamma_degrees":float(np.rad2deg(g)),
                      "width":float(x),"length":float(y),"height":float(z)}
                     for g,(x,y,z) in zip(gammas,np.ptp(vertices,axis=1),strict=True)]
    extrema = {}
    for k,axis in enumerate("xyz"):
        state_coordinates = vertices[:,:,k]
        for name,target,select in (("min",low[k],np.argmin),("max",high[k],np.argmax)):
            s,v = map(int,np.unravel_index(select(state_coordinates),state_coordinates.shape))
            ties = np.abs(state_coordinates-target)<=BOUND_TOLERANCE
            states = np.flatnonzero(np.any(ties,axis=1))
            ids = np.flatnonzero(np.any(ties,axis=0))
            extrema[f"{axis}_{name}"] = {"value":float(target),"gamma_radians":float(gammas[s]),
                "gamma_degrees":float(np.rad2deg(gammas[s])),"vertex":v,
                "panels":np.flatnonzero(np.any(faces==v,axis=1)).tolist(),
                "tied_vertices":ids.tolist(),
                "tied_state_count":len(states),
                "tied_gamma_range_degrees":[float(np.rad2deg(gammas[i])) for i in (states[0],states[-1])]}
    box["extrema"] = extrema
    return box


def missed_extrema(sampled, dense, angles, limit):
    additions = {}
    for k,axis in enumerate("xyz"):
        for side,key in (("min","lower"),("max","upper")):
            name = f"{axis}_{side}"
            delta = dense[key][k]-sampled[key][k]
            if side=="min":
                delta = -delta
            if delta > BOUND_TOLERANCE:
                additions[name] = dense["extrema"][name]
    if limit is not None and dense["height"]>limit:
        for side in ("min","max"):
            name = f"z_{side}"
            additions[name] = dense["extrema"][name]
    return {name:v for name,v in additions.items()
            if all(abs(v["gamma_radians"]-g)>ANGLE_TOLERANCE for g in angles)}
