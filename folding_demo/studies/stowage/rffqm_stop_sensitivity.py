"""Audit fixed boxes when a 3° local tolerance has added input shortfall."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import time

import numpy as np

from folding_demo.geometry import GeometryError
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs
from folding_demo.studies.rffqm_modes.rffqm_alternate_repair import check_additional_states
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs, measurements
from folding_demo.rffqm_refined_verification import verify_refined
from folding_demo.rffqm_stowage_box import box_from_vertices
from .rffqm_stop_control import FoldReplay, control_box, read_archive, select_hinges
from .rffqm_stowage_verify import CM, HEIGHT

REVISION = "e3f78d2835baee9ab729873586f189e46d907cb9"
SOURCE = Path("outputs/rffqm_stop_control/verification.json.gz")
OUTPUT = Path("outputs/rffqm_stop_sensitivity")
FILES = ("results.csv", "box_vs_extra_shortfall.png", "verification.json.gz", "reproduce.txt")
EPSILONS = (0.,.001,.003,.005,.006,.01,.1)
BRACKET_STEP = 1e-7


def saved_inputs():
    raw = (REPOSITORY_ROOT/SOURCE).read_bytes()
    pinned = subprocess.check_output(["git","show",f"{REVISION}:{SOURCE.as_posix()}"],cwd=REPOSITORY_ROOT)
    if raw!=pinned:
        raise ValueError("Local stopping evidence differs from the pinned revision")
    prior = json.loads(gzip.decompress(raw))
    saved, source = read_archive()
    by_name = {r["design"]:r for r in prior["designs"]}
    for name,_,r in saved:
        if r["design"]["x"]!=by_name[name]["point"]["x"]:
            raise ValueError(f"Mismatched full-precision geometry for {name}")
    return saved,by_name,prior["leading_extensions"],{
        "revision":REVISION,"archive":str(SOURCE),"sha256":hashlib.sha256(raw).hexdigest(),
        "stowage_input":source}


class NestedStops:
    """All boxes are prefixes of one list of sampled engine activations."""

    def __init__(self,replay,control):
        self.replay = replay
        self.stop = control["samples"][-1]["gamma_radians"]
        self.points = {}
        self.add_saved(control["samples"])
        self.points[0.] = self.stop

    def epsilon(self,gamma):
        return float(np.rad2deg(self.stop-gamma))

    def add_saved(self,states):
        for sample in states:
            gamma = sample["gamma_radians"]
            self.points.setdefault(self.epsilon(gamma),gamma)

    def add(self,epsilons):
        for e in epsilons:
            e = float(e)
            gamma = float(self.stop-np.deg2rad(e))
            if not 0<=gamma<=np.pi:
                raise GeometryError("Stop is outside the engine path")
            self.points.setdefault(e,gamma)

    def measure(self):
        self.errors = np.array(sorted(self.points))
        self.angles = np.array([self.points[e] for e in self.errors])
        self.vertices = np.asarray([self.replay.fold(g) for g in self.angles])
        lo = np.minimum.accumulate(self.vertices.min(axis=1),axis=0)
        hi = np.maximum.accumulate(self.vertices.max(axis=1),axis=0)
        self.spans = hi-lo
        self.areas = self.spans[:,0]*self.spans[:,1]

    def upper_index(self,epsilon):
        return int(np.searchsorted(self.errors,epsilon,side="right"))

    def box(self,epsilon):
        i = self.upper_index(epsilon)
        b = box_from_vertices(self.vertices[:i],self.angles[:i],self.replay.faces,details=True)
        b.pop("states")
        for v in b["extrema"].values():
            v["epsilon_degrees"] = self.epsilon(v["gamma_radians"])
        return b

    def refine_faces(self,epsilons):
        self.measure()
        additions = set()
        by_angle = {g:i for i,g in enumerate(self.angles)}
        for e in epsilons:
            end = self.upper_index(e)-1
            for face in self.box(e)["extrema"].values():
                if face["tied_state_count"]!=1:
                    continue
                i = by_angle[face["gamma_radians"]]
                lo = self.errors[max(0,i-1)]
                hi = self.errors[min(end,i+1)]
                additions.update(np.linspace(lo,hi,9)[1:-1])
        self.add(additions)


def first_bracket(xs,values):
    """Locate the first observed nonpositive-to-positive transition."""
    for i,(lo,hi) in enumerate(zip(values,values[1:])):
        if lo<=0<hi:
            return float(xs[i]),float(xs[i+1])
    return None


def height_limit(sweep):
    for _ in range(30):
        sweep.measure()
        start = sweep.upper_index(0.)-1
        bounds = first_bracket(sweep.errors[start:],sweep.spans[start:,2]-HEIGHT)
        if not bounds or bounds[1]-bounds[0]<=BRACKET_STEP:
            return bounds
        sweep.add([sum(bounds)/2])
    raise RuntimeError("Height limit refinement did not reach its spacing")


def mode_values(sweeps,modes,eps):
    """Area difference for the four shapes and for the height-qualified subset."""
    arrays = {}
    for mode in ("A","T2"):
        sw = [s for name,s in sweeps.items() if modes[name]==mode]
        indices = [np.searchsorted(s.errors,eps,side="right")-1 for s in sw]
        area = np.asarray([s.areas[i] for s,i in zip(sw,indices,strict=True)])
        qualifies = np.asarray([s.spans[i,2]<=HEIGHT for s,i in zip(sw,indices,strict=True)])
        arrays[mode] = (area.min(axis=0), np.where(qualifies,area,np.inf).min(axis=0))
    a,t = arrays["A"],arrays["T2"]
    fits = np.isfinite(t[1]) & np.isfinite(a[1])
    return t[0]-a[0],t[1][fits]-a[1][fits],fits


def tradeoff(sweeps,modes):
    """Share each tested positive excess angle and refine both comparisons."""
    for _ in range(30):
        common = sorted({e for s in sweeps.values() for e in s.points if 0<=e<=max(EPSILONS)})
        for s in sweeps.values():
            s.add(common)
            s.measure()
        difference,fit_difference,fits = mode_values(sweeps,modes,common)
        first = first_bracket(common,difference)
        both = first_bracket(np.array(common)[fits],fit_difference)
        new = [sum(b)/2 for b in (first,both) if b and b[1]-b[0]>BRACKET_STEP]
        if not new:
            return {"xy_crossover":first,"joint_fit_crossover":both,
                    "joint_fit_max_epsilon":max(np.array(common)[fits],default=None)}
        for s in sweeps.values():
            s.add(new)
    raise RuntimeError("Area crossover refinement did not reach its spacing")


def prepare(saved,previous):
    details, sweeps, modes = {}, {}, {}
    for name,mode,r in saved:
        p = r["design"]
        cfg = config_for(p,layout_configs(6,.50)[0])
        replay = FoldReplay(p,cfg)
        choices,_ = select_hinges(replay.creases,replay.k,(4,6),replay.high.input_crease)
        member = choices["perimeter"]
        base = control_box(replay,member,rapid=mode=="T2")
        prior = previous[name]["controls"]["perimeter"]
        np.testing.assert_allclose([base["box"][k] for k in ("footprint","height","width","length")],
                                   [prior["box"][k] for k in ("footprint","height","width","length")],atol=1e-9,rtol=0)
        ids = [replay.creases[i].id for i in member]
        if ids!=[p["id"] for p in prior["controlled_hinges"]]:
            raise RuntimeError("Perimeter hinge selection changed")
        for side in ("passing","failing"):
            np.testing.assert_allclose(base["bracket"][side]["local_degrees"],
                                       prior["bracket"][side]["local_degrees"],rtol=0,atol=1e-8)
        sweep = NestedStops(replay,base)
        sweep.add_saved(base["bracket"]["samples"])
        sweep.add([*EPSILONS,*np.arange(401)/4000])
        for _ in range(2):
            sweep.refine_faces([*EPSILONS,sweep.epsilon(base["bracket"]["failing"]["gamma_radians"])])
        sweeps[name],modes[name] = sweep,mode
        details[name] = {"mode":mode,"point":p,"k":base["k"],"hinges":ids,
                         "mapping":base["mapping"],"local_height_bracket":{
                             side:base["bracket"][side] for side in ("passing","failing")},
                         "nominal_input_shortfall_degrees":float(np.rad2deg(np.pi-sweep.stop))}
    return details,sweeps,modes


def boxes_and_brackets(details,sweeps,modes):
    for s in sweeps.values():
        height_limit(s)
    crossing = tradeoff(sweeps,modes)
    # The shared samples can expose an earlier extremum. Verify the resulting brackets.
    for name,s in sweeps.items():
        brackets = height_limit(s)
        details[name]["epsilon_height_bracket"] = brackets
        critical = sorted({*EPSILONS,*(brackets or ()),
                           *(crossing["xy_crossover"] or ()),*(crossing["joint_fit_crossover"] or ())})
        s.add(critical)
        s.measure()
        rows = []
        for e in critical:
            box = s.box(e)
            for face,ex in box["extrema"].items():
                g = ex["gamma_radians"]
                i = ex["vertex"]
                k = "xyz".index(face[0])
                precise = s.replay.precise(g)[i,k]
                ex["precision_coordinate_cm"] = CM*float(precise)
                ex["coordinate_check_error_cm"] = CM*abs(float(precise)-ex["value"])
            rows.append({"epsilon_degrees":e,"earliest_engine_degrees":float(np.rad2deg(s.points[e])),
                         "sample_count":s.upper_index(e),"box":box})
        details[name]["boxes"] = rows
        details[name]["curve"] = [{"epsilon_degrees":float(e),"height_cm":CM*float(d[2]),
                                  "footprint_cm2":CM**2*float(a)}
                                 for e,d,a in zip(s.errors,s.spans,s.areas,strict=True) if e>=0]
        details[name]["sample_activations_radians"] = s.angles.tolist()
    return crossing


def verify_base(job):
    name,_,r = job
    p = r["design"]
    v = verify_refined(p["x"],config_for(p,layout_configs(6,.50)[0]))
    if not v["passed"]:
        raise RuntimeError(f"{name} failed base verification")
    np.testing.assert_allclose(list(measurements(v).values()),list(measurements(r["verification"]).values()),rtol=0,atol=1e-8)
    print(f"{name}: deployment and complete base collision replay passed",flush=True)
    return v


def supplemental(job):
    name,design,base,previous_design,extension = job
    previous_case = previous_design["controls"]["perimeter"]
    checked = {s["gamma_radians"] for s in previous_case["samples"]} if previous_case["stopping_verified"] else set()
    if extension and extension["passed"] and extension["design"]==name:
        checked.update(extension["extra_activations"])
    requested = design["sample_activations_radians"]
    v = dict(base)
    cfg = config_for(design["point"],layout_configs(6,.50)[0])
    extra = check_additional_states(v,design["point"],cfg,set(requested)-checked)
    print(f"{name}: {len(extra)} new states, {'passed' if v['passed'] else v['rejection_stage']}",flush=True)
    prefixes = {}
    if not v["passed"]:
        # Keep a passing prefix eligible even if a later sensitivity level flags.
        for row in design["boxes"]:
            e = row["epsilon_degrees"]
            result = dict(base)
            check_additional_states(result,design["point"],cfg,set(requested[:row["sample_count"]])-checked)
            prefixes[e] = {"passed":result["passed"],"screen":result.get("additional_collision")}
    return {"passed":v["passed"],"new_angles":extra,"reused_stopping_states":len(set(requested)&checked),
            "screen":v.get("additional_collision"),"prefixes":prefixes}


def run(args):
    from .rffqm_stop_sensitivity_outputs import save

    protect_inputs(args.output_dir,(*FILES,"verification.partial.json.gz"),[SOURCE])
    started = time.perf_counter()
    saved, previous, extensions, source = saved_inputs()
    with ProcessPoolExecutor(args.workers) as executor:
        base = {row[0]:executor.submit(verify_base,row) for row in saved}
        details,sweeps,modes = prepare(saved,previous)
        crossing = boxes_and_brackets(details,sweeps,modes)
        print(f"Height brackets: {[(n,v['epsilon_height_bracket']) for n,v in details.items()]}",flush=True)
        print(f"Area crossover: {crossing['xy_crossover']}",flush=True)
        checked = {}
        for name,d in details.items():
            d["base_verification"] = base[name].result()
            checked[name] = executor.submit(supplemental,(name,d,d["base_verification"],previous[name],extensions.get(d["mode"])))
        for name,f in checked.items():
            details[name]["collision_verification"] = f.result()
    command = ("conda run --no-capture-output -n origami python -m folding_demo.rffqm_stop_sensitivity "+
               shlex.join(["--workers",str(args.workers),"--output-dir",str(args.output_dir)]))
    save({"source":source,"designs":details,"crossing":crossing,"command":command,
          "elapsed_seconds":time.perf_counter()-started},args.output_dir)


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
