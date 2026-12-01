"""Compare fixed stowage boxes under an ideal local hinge-angle allowance."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import time

import numpy as np

from .crease_control_study import grid_position, input_shortfall, measured_input_angle, multiplier_groups, on_boundary
from folding_demo.evaluate import build_model
from folding_demo.geometry import GeometryError, check_geometry
from folding_demo.near_closure_creases import measure_rotations
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from folding_demo.studies.rffqm_modes.rffqm_alternate_repair import check_additional_states
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs, measurements
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh, float_vertices
from folding_demo.rffqm_refined_verification import verify_refined
from folding_demo.rffqm_stowage_box import box_from_vertices
from .rffqm_stowage_outputs import winners
from .rffqm_stowage_verify import CM, DENSE, HEIGHT

SOURCE = Path("outputs/rffqm_stowage_study/verification.json.gz")
REVISION = "fa54baee437c216fec37cd896f30a0fa9362dcfc"
OUTPUT = Path("outputs/rffqm_stop_control")
FILES = ("comparison.csv","height_vs_local_tolerance.png","verification.json.gz","reproduce.txt")
ALLOWANCE = 3.
LOCAL = tuple(np.arange(301)/100)
REFINE_PASSES = 2
BRACKET_RESOLUTION = 1e-4
ROTATION_TOLERANCE = np.deg2rad(1e-7)
CHOICES = ("input", "perimeter", "anywhere")


def read_archive():
    raw = (REPOSITORY_ROOT/SOURCE).read_bytes()
    pinned = subprocess.check_output(["git","show",f"{REVISION}:{SOURCE.as_posix()}"],cwd=REPOSITORY_ROOT)
    if raw!=pinned:
        raise ValueError("Stowage archive differs from the pinned revision")
    data = json.loads(gzip.decompress(raw))
    selected = winners(data)
    rows = [("A_saved","A",selected["A"][0]),("A_redesigned","A",selected["A"][2]),
            ("T2_saved","T2",selected["T2"][0]),("T2_fallback","T2",selected["T2"][2])]
    return rows,{"archive":str(SOURCE),"revision":REVISION,"sha256":hashlib.sha256(raw).hexdigest()}


def activation(local_degrees, k):
    """Map unsigned rotation remaining on the controlled hinge to original gamma."""
    if local_degrees==180.:
        return 0.
    g = float(np.pi-input_shortfall(np.deg2rad(local_degrees),k))
    if local_degrees > 0 and g==np.pi:
        raise GeometryError("Nonzero local shortfall rounded to exact closure")
    return g


def residual_degrees(gamma, k):
    return np.rad2deg(input_shortfall(np.pi-np.asarray(gamma),1/np.abs(k)))


def select_hinges(creases, factors, layout, input_edge):
    boundary = [tuple(v for v in c.vertices if on_boundary(v,layout)) for c in creases]
    groups = multiplier_groups(factors)
    first_accessible = next(group for group in groups if any(boundary[i] for i in group))
    original = next(i for i,c in enumerate(creases) if c.vertices==input_edge)
    return {"input":[original],"perimeter":[i for i in first_accessible if boundary[i]],
            "anywhere":groups[0]}, boundary


class FoldReplay:
    """Cache measured panel motion and escalate inconsistent float64 states."""

    def __init__(self, point, cfg):
        self.model = build_model(point["x"],cfg)
        self.point = point
        self.faces = self.model.faces
        self.flat_vertices = self.model.flat_vertices
        self.high = PreciseMesh(point["x"],self.model,PRECISIONS[-1])
        self.precise_flat = float_vertices(self.high.flat)
        self.creases = self.high.creases
        self.k = np.array([float(v) for v in self.high.factors])
        self.precision_replays = {}

    @cache
    def precise(self,gamma):
        return float_vertices(self.high.fold(gamma)[0])

    @cache
    def measure(self,gamma):
        residual = np.deg2rad(residual_degrees(gamma,self.k))
        expected = -np.sign(self.k)*(np.pi-residual)

        def observed(v,flat):
            check_geometry(flat,v,self.faces)
            angle, remaining = measure_rotations(v,self.faces,self.creases)
            error = np.max(np.abs(np.angle(np.exp(1j*(angle-expected)))))
            if error>ROTATION_TOLERANCE:
                raise GeometryError(f"Signed panel-normal residual error {error:.3g} rad")
            return v,angle,remaining

        try:
            return observed(self.model.fold(gamma),self.flat_vertices)
        except GeometryError as exc:
            low = PreciseMesh(self.point["x"],self.model,PRECISIONS[0])
            a = float_vertices(low.fold(gamma)[0])
            b = self.precise(gamma)
            np.testing.assert_allclose(a,b,rtol=0,atol=1e-10)
            self.precision_replays[gamma] = str(exc)
            return observed(b,self.precise_flat)

    def fold(self,gamma):
        return self.measure(float(gamma))[0]

    def box(self,gammas):
        return box_from_vertices(np.asarray([self.fold(g) for g in gammas]),gammas,self.faces,details=True)


def envelope(replay, values, k):
    """Compute fixed dimensions for all prefix intervals on the sampled grid."""
    radii = sorted(set(values))
    gammas = [activation(r,k) for r in radii]
    vertices = np.asarray([replay.fold(g) for g in gammas])
    low = np.minimum.accumulate(vertices.min(axis=1),axis=0)
    high = np.maximum.accumulate(vertices.max(axis=1),axis=0)
    return radii,gammas,high-low


def refine_local(replay,k,rapid):
    radii = set(LOCAL)
    if rapid:
        # Control is normally very close to closure during the T2 knee.
        probes = np.deg2rad(180.-np.arange(1,121)/4000)
        radii.update(float(r) for r in residual_degrees(probes,k) if 0 < r < ALLOWANCE)
    for _ in range(REFINE_PASSES):
        ordered = sorted(radii)
        gammas = [activation(r,k) for r in ordered]
        b = replay.box(gammas)
        by_angle = {g:i for i,g in enumerate(gammas)}
        owners = {by_angle[v["gamma_radians"]] for v in b["extrema"].values()
                  if v["tied_state_count"]==1}
        for i in owners:
            lo,hi = ordered[max(0,i-1)],ordered[min(len(ordered)-1,i+1)]
            radii.update(map(float,np.linspace(lo,hi,11)[1:-1]))
    return radii


def height_bracket(replay, values, k):
    """Bracket the first sampled fixed-box height over 4 cm."""
    coarse = {*values, *map(float,np.arange(31,121)/10), *map(float,np.arange(25,361)/2)}
    for _ in range(6):
        samples = []
        z_min, z_max = np.inf, -np.inf
        for r in sorted(coarse):
            g = activation(r,k)
            z = replay.fold(g)[:,2]
            z_min,z_max = min(z_min,z.min()),max(z_max,z.max())
            height = float(z_max-z_min)
            samples.append({"local_degrees":r,"gamma_radians":g,"height_cm":CM*height})
            if height>HEIGHT:
                break
        else:
            return None
        if len(samples)==1:
            raise GeometryError("Endpoint stacking exceeds the box height")
        lo,hi = [s["local_degrees"] for s in samples[-2:]]
        if hi-lo<=BRACKET_RESOLUTION:
            return {"passing":samples[-2],"failing":samples[-1],"samples":samples}
        coarse.update(map(float,np.linspace(lo,hi,11)[1:-1]))
    raise RuntimeError("Height refinement did not reach the declared local grid spacing")


def check_mapping(replay, members, radii, gammas):
    expected = np.deg2rad(radii)[:,None]
    measured = np.asarray([replay.measure(g)[2][members] for g in gammas])
    monotone = bool(np.all(np.diff(measured,axis=0)>-ROTATION_TOLERANCE))
    error = float(np.max(np.abs(measured-expected)))
    if not monotone or error>ROTATION_TOLERANCE:
        raise GeometryError("Panel normals disagreed with the local-angle mapping")
    roots = []
    g = np.asarray(gammas[::-1])
    # Supply a stop just beyond 3° so a rounded endpoint can still be bracketed.
    k = replay.k[members[0]]
    g = np.r_[activation(3.01,k),g]
    for index in members:
        def remaining(gamma):
            return replay.measure(float(gamma))[2][index]

        measured_line = np.array([remaining(z) for z in g])
        for target in (.5,1.5,3.):
            local = np.deg2rad(target)
            rooted = measured_input_angle(local,g,measured_line,remaining)
            roots.append({"hinge":replay.creases[index].id,"local_degrees":target,
                          "root_gamma_degrees":float(np.rad2deg(rooted)),
                          "mapped_gamma_degrees":float(np.rad2deg(activation(target,k))),
                          "difference_degrees":float(np.rad2deg(rooted-activation(target,k)))})
    return {"monotone_measured":monotone,"max_residual_error_degrees":float(np.rad2deg(error)),
            "max_root_difference_degrees":max(abs(r["difference_degrees"]) for r in roots),"roots":roots}


def describe_extrema(replay, box, local):
    for v in box["extrema"].values():
        g = v["gamma_radians"]
        v["local_degrees"] = local[g]
        remaining = replay.measure(g)[2]
        v["max_hinge_shortfall_degrees"] = float(np.rad2deg(remaining.max()))
        v["most_open_hinges"] = [replay.creases[i].id for i in np.flatnonzero(
            np.isclose(remaining,remaining.max(),rtol=1e-9,atol=1e-10))]
        v["precise_coordinate_difference_cm"] = CM*float(np.max(np.abs(replay.precise(g)-replay.fold(g))))


def control_box(replay, members, rapid):
    k = float(replay.k[members[0]])
    values = refine_local(replay,k,rapid)
    radii,gammas,spans = envelope(replay,values,k)
    box = replay.box(gammas)
    describe_extrema(replay,box,dict(zip(gammas,radii,strict=True)))
    mapping = check_mapping(replay,members,radii,gammas)
    bracket = height_bracket(replay,values,k)
    samples = [{"local_degrees":r,"gamma_radians":g,"height_cm":CM*float(d[2])}
               for r,g,d in zip(radii,gammas,spans,strict=True)]
    return {"k":k,"box":box,"mapping":mapping,"samples":samples,"bracket":bracket,
            "height_margin_cm":CM*(HEIGHT-box["height"])}


def diagnostic(replay, gamma):
    v = replay.fold(gamma)
    residual = replay.measure(gamma)[2]
    precise, _ = measure_rotations(replay.precise(gamma),replay.faces,replay.creases)
    hinges = sorted(({"id":c.id,"factor":float(replay.k[i]),"remaining_degrees":float(np.rad2deg(residual[i]))}
                     for i,c in enumerate(replay.creases)),key=lambda p:-p["remaining_degrees"])
    return {"gamma_degrees":float(np.rad2deg(gamma)),"minimum_vertex":int(np.argmin(v[:,2])),
            "minimum_z_cm":CM*float(v[:,2].min()),
            "largest_signed_rotation_difference_degrees":float(np.rad2deg(
                np.max(abs(np.angle(np.exp(1j*(precise-replay.measure(gamma)[1]))))))),
            "hinges":hinges}


def replay_design(job):
    label,mode,saved = job
    point = saved["design"]
    cfg = config_for(point,layout_configs(6,.50)[0])
    v = verify_refined(point["x"],cfg)
    if not v["passed"]:
        raise RuntimeError(f"{label} did not reproduce saved path verification")
    np.testing.assert_allclose(list(measurements(v).values()),
                               list(measurements(saved["verification"]).values()),atol=1e-8,rtol=0)
    replay = FoldReplay(point,cfg)
    original = replay.box(DENSE)
    np.testing.assert_allclose([original[k] for k in ("width","length","height","footprint")],
                               [saved["dense_box"][k] for k in ("width","length","height","footprint")],
                               atol=1e-8,rtol=0)
    selected,boundary = select_hinges(replay.creases,replay.k,(4,6),replay.high.input_crease)
    hinges = [{"id":c.id,"vertices":c.vertices,"coordinates":[grid_position(i,(4,6)) for i in c.vertices],
               "panel_ids":[c.right_face,c.left_face],"perimeter_vertices":boundary[i],"k":float(replay.k[i])}
              for i,c in enumerate(replay.creases)]
    cases = {}
    for choice,members in selected.items():
        same = next((c for c in cases.values() if np.isclose(abs(c["k"]),abs(replay.k[members[0]]),
                                                           atol=0,rtol=1e-10)),None)
        if same:
            samples = same["samples"]
            result = {**same,"mapping":check_mapping(replay,members,[p["local_degrees"] for p in samples],
                                                     [p["gamma_radians"] for p in samples])}
        else:
            result = control_box(replay,members,rapid=mode=="T2")
            if result["height_margin_cm"]>=0:
                supplemental = dict(v)
                check_additional_states(supplemental,point,cfg,(r["gamma_radians"] for r in result["samples"]))
                result["stopping_collision"] = supplemental.get("additional_collision")
                result["stopping_verified"] = supplemental["passed"]
            else:
                result["stopping_collision"] = None
                result["stopping_verified"] = False
        cases[choice] = {**result,"controlled_hinges":[hinges[i] for i in members]}
        print(f"{label} {choice}: {CM*result['box']['height']:.6f} cm high, "
              f"{CM**2*result['box']['footprint']:.6f} cm², "
              f"{'verified' if result['stopping_verified'] else 'outside verified cap'}",flush=True)
    return {"design":label,"mode":mode,"point":point,"original_input_box":original,
            "source_label":saved["label"],"verification":v,"controls":cases,"hinges":hinges,
            "float64_escalation_reasons":replay.precision_replays,
            "at_179_99":diagnostic(replay,np.deg2rad(179.99)) if label=="T2_saved" else None}


def leading(reports):
    selected = {}
    for mode in ("A","T2"):
        eligible = [(r,c,r["controls"][c]) for r in reports if r["mode"]==mode for c in ("input","perimeter")
                    if r["controls"][c]["stopping_verified"]]
        if eligible:
            selected[mode] = min(eligible,key=lambda item:item[2]["box"]["footprint"])
    return selected


def check_extension(job):
    report, choice, case = job
    bracket = case["bracket"]
    if bracket is None or bracket["passing"]["local_degrees"]<=ALLOWANCE:
        return None
    p = report["point"]
    cfg = config_for(p,layout_configs(6,.50)[0])
    v = dict(report["verification"])
    extra = check_additional_states(v,p,cfg,(s["gamma_radians"] for s in bracket["samples"][:-1]
                                               if s["local_degrees"]>ALLOWANCE))
    print(f"{report['design']} {choice} extension: {'verified' if v['passed'] else v['rejection_stage']}",flush=True)
    return {"design":report["design"],"choice":choice,"extra_activations":extra,
            "passed":v["passed"],"collision":v.get("additional_collision")}


def run(args):
    from .rffqm_stop_outputs import save

    protect_inputs(args.output_dir,(*FILES,"verification.partial.json.gz"),[SOURCE])
    started = time.perf_counter()
    jobs,source = read_archive()
    with ProcessPoolExecutor(args.workers) as executor:
        reports = list(executor.map(replay_design,jobs))
        leaders = leading(reports)
        extensions = dict(zip(leaders,executor.map(check_extension,leaders.values()),strict=True))
    command = ("conda run --no-capture-output -n origami python -m folding_demo.rffqm_stop_control "+
               shlex.join(["--workers",str(args.workers),"--output-dir",str(args.output_dir)]))
    save({"source":source,"designs":reports,"leading_extensions":extensions,
          "elapsed_seconds":time.perf_counter()-started,"command":command},args.output_dir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=OUTPUT)
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    if args.workers<1:
        parser.error("Use at least one worker")
    run(args)


if __name__=="__main__":
    main()
