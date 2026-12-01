"""Pinned controls and dense verification for fixed-box stowage."""

import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from .enclosure_redesign_study import DENSE_ANGLES, SOLVE_ANGLES
from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.evaluate import build_model
from folding_demo.geometry import GeometryError
from .near_closure_study import CM, HEIGHT_LIMIT
from folding_demo.studies.rffqm_modes.rffqm_alternate_repair import check_additional_states
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for, mode_key
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs, measurements
from folding_demo.studies.rffqm_modes.rffqm_mode_coverage import coverage, footprint
from folding_demo.rffqm_refined_verification import PreciseScreenModel, precise_models, verify_refined
from folding_demo.rffqm_stowage_box import box_dimensions, missed_extrema

SOURCE = Path("outputs/rffqm_alternate_followup/verification.json.gz")
REVISION = "fbbc0da56a9a2edcee43780d4dce31bb13ba2346"
DENSE = tuple(map(float,np.deg2rad(DENSE_ANGLES)))
INITIAL = tuple(map(float,np.deg2rad(SOLVE_ANGLES)))
HEIGHT = HEIGHT_LIMIT/CM
FLOOR = .50


def read_archive():
    raw = (REPOSITORY_ROOT/SOURCE).read_bytes()
    pinned = subprocess.check_output(["git","show",f"{REVISION}:{SOURCE.as_posix()}"],cwd=REPOSITORY_ROOT)
    if raw!=pinned:
        raise ValueError("The saved witnesses differ from the pinned revision")
    d = json.loads(gzip.decompress(raw))
    archive = {mode:[r for r in d["verified"][mode] if coverage(r)>=FLOOR] for mode in ("A","T2")}
    return archive, {"archive":str(SOURCE),"revision":REVISION,"sha256":hashlib.sha256(raw).hexdigest()}


def check_stowage(job):
    label, point, angles, limit, repair, control = job
    original = config_for(point,layout_configs(6,FLOOR)[0])
    dense, sampled, verification, error = None, None, None, None
    extra = []
    try:
        model = build_model(point["x"],original)
        dense = box_dimensions(model,DENSE,details=True)
        sampled = box_dimensions(model,angles)
    except GeometryError as exc:
        error = str(exc)
    initial_height_pass = dense is not None and (limit is None or dense["height"]<=limit)
    if control or initial_height_pass or error:
        verification = verify_refined(point["x"],original)
        if verification["passed"] and (error or verification["precision_path"]):
            try:
                model = build_model(point["x"],original)
                mesh = precise_models(point["x"],model)[-1]
                precise = PreciseScreenModel(model,mesh,{})
                dense = box_dimensions(precise,DENSE,details=True)
                sampled = box_dimensions(precise,angles)
                error = None
            except GeometryError as exc:
                error = str(exc)
        height_pass = dense is not None and (limit is None or dense["height"]<=limit)
        if verification["passed"] and height_pass and not error and not control:
            extra = check_additional_states(verification,point,original,(*DENSE,*(g for g,_,_ in repair)))
    additions = missed_extrema(sampled,dense,angles,limit) if dense and sampled else {}
    signed = HEIGHT-dense["height"] if dense else None
    verified = bool(verification and verification["passed"] and not error)
    height_pass = bool(dense and (limit is None or dense["height"]<=limit))
    stage = ("stowage_geometry" if error else "fixed_box_height" if not height_pass
             else verification["rejection_stage"] if verification else "unverified")
    passed = verified and height_pass
    print(f"{label}: {'verified' if passed else stage}, "
          f"box {CM*dense['height']:.6f} cm high, {CM**2*dense['footprint']:.6f} cm²"
          if dense else f"{label}: {stage}",flush=True)
    return {"label":label,"design":point,"dense_box":dense,"solve_box":sampled,
            "height_margin_cm":None if signed is None else CM*signed,"passed":passed,
            "passes_other_checks":verified,"blocking_check":None if passed else stage,
            "geometry_failure":error,"extra_collision_angles":extra,"new_extrema":additions,
            "verification":verification}


def controls_and_seeds(archive, executor):
    saved = {mode:min(records,key=footprint) for mode,records in archive.items()}
    jobs = [(f"{mode}_saved",r["design"],INITIAL,HEIGHT,(),True) for mode,r in saved.items()]
    controls = dict(zip(saved,executor.map(check_stowage,jobs),strict=True))
    modes = {}
    for mode,r in saved.items():
        control = controls[mode]
        if not control["passes_other_checks"]:
            raise RuntimeError(f"{mode} failed its saved deployment or collision replay")
        np.testing.assert_allclose(list(measurements(control["verification"]).values()),
                                   list(measurements(r["verification"]).values()),rtol=0,atol=1e-8)
        points = []
        for witness in archive[mode]:
            point = witness["design"]
            model = build_model(point["x"],config_for(point,layout_configs(6,FLOOR)[0]))
            try:
                b = box_dimensions(model,DENSE)
            except GeometryError:
                continue
            points.append({**point,"seed_source":witness["label"],"seed_box":b})
        points.sort(key=lambda p:(p["seed_box"]["height"],p["seed_box"]["footprint"]))
        assert len({mode_key(p) for p in points})==1
        modes[mode] = {"saved":r["design"],"seeds":points}
    return controls,modes
