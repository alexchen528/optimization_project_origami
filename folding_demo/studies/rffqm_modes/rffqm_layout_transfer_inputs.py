"""Pinned controls and a small 4×6 signed-mode pilot."""

from dataclasses import asdict, replace
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import qmc

from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.config import GeneralBoundary46Config
from folding_demo.evaluate import build_model, evaluate_design, model_from_parameters
from folding_demo.studies.miura.final_baseline_audit import RELATIVE_GUARD
from folding_demo.studies.stowage.near_closure_study import CM
from .rffqm_boundary_followup import candidate, config_for, mode_key
from .rffqm_general_boundary import general_configs
from .rffqm_mode_coverage import seed_score
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh, float_vertices
from folding_demo.rffqm_refined_verification import verify_refined

REVISION = "d1b052e5e866ce4004d4779e209da6e4c0086d49"
COVERAGE_SOURCE = Path("outputs/rffqm_mode_coverage/verification.json.gz")
GENERAL_SOURCE = Path("outputs/rffqm_general_boundary/verification.json")
SWEEP_SOURCE = Path("outputs/layout_sweep/report.json")
SOURCES = (COVERAGE_SOURCE, GENERAL_SOURCE, SWEEP_SOURCE)
PILOT_SEED = 816431
PILOT_POINTS_PER_ASSIGNMENT = 32


def layout_configs(columns, floor=None, angles=None):
    if columns not in (4, 6):
        raise ValueError("This study compares 4×4 and 4×6 layouts")
    original, guarded = general_configs()
    if columns == 6:
        cls = GeneralBoundary46Config
        dimensions = dict(panel_rows=4, panel_columns=6, initial=cls.initial, bounds=cls.bounds,
                          boundary_signs=cls.boundary_signs)
        original, guarded = (cls(**(asdict(c) | dimensions)) for c in (original, guarded))
    options = {"coverage_target": (4., 3.)}
    if angles is not None:
        options["deployment_gammas"] = angles
    return (replace(original, **options, min_coverage=floor),
            replace(guarded, **options, min_coverage=None if floor is None else floor*(1+RELATIVE_GUARD)))


def load_inputs():
    provenance = {}

    def read(path):
        raw = (REPOSITORY_ROOT/path).read_bytes()
        pinned = subprocess.check_output(["git", "show", f"{REVISION}:{path.as_posix()}"], cwd=REPOSITORY_ROOT)
        if pinned != raw:
            raise ValueError(f"{path} differs from its pinned input")
        provenance[str(path)] = hashlib.sha256(raw).hexdigest()
        return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)

    c = read(COVERAGE_SOURCE)
    controls, warm = {}, {}
    for name in ("A", "B2"):
        rows = {r["label"]: r for r in c["verified_by_mode"][name]}
        warm[name] = [v["design"] for v in rows.values()]
        for cell in c["cells"]:
            if cell["mode"] == name and cell["floor"] in (.45, .50):
                p = rows[cell["winner"]]
                verified = p["verification"]
                controls[name, cell["floor"]] = {
                    "design": p["design"], "published": measurements(verified),
                    "published_verification": verification_outcome(verified),
                }
    del c
    g = read(GENERAL_SOURCE)
    b = next(r for r in g["searches"] if r["family"] == "B7")
    known_crossing = candidate(b, next(q for q in b["checks"] if q["check_id"] == b["ranked_checks"][0]["check_id"]))
    keys = {mode_key(v["design"]): name for (name,_), v in controls.items()}
    for p in g["pilot"]["candidates"]:
        if mode_key(p) in keys:
            warm[keys[mode_key(p)]].append(p)
    del g
    l = read(SWEEP_SOURCE)
    span = next(c["winner"] for c in l["cases"] if
                (c["panel_rows"], c["panel_columns"], c["minimum_width_cm"],
                 c["activation_half_width_degrees"], c["family"]) == (4, 6, 40., 5., "uniform"))
    return controls, warm, known_crossing, span, {"revision": REVISION, "sha256": provenance}


def measurements(v):
    m = v["evaluation"]["measurements"]
    dense = v["dense_deployment"]
    return {"footprint_cm2": CM**2*m["folded"]["projected_rectangle_area"], "sheet_cm2": CM**2*m["material_area"],
            "coverage": dense["worst_coverage"]["value"], "gamma_degrees": dense["worst_coverage"]["activation_gamma_degrees"],
            "width_cm": dense["worst_width"]["centimeters"], "length_cm": dense["worst_length"]["centimeters"]}


def verification_outcome(verification):
    legacy = verification["legacy"]
    return {"stage": verification.get("stage_reached"), "passed": verification["passed"],
            "standard": (verification["standard"] or {"status":legacy["standard_collision_status"]})["status"],
            "near": (verification["near"] or {"status":legacy["near_closure_status"]})["status"]}


def replay_job(job):
    label, columns, p, floor, control = job
    config = config_for(p, layout_configs(columns, floor)[0])
    v = verify_refined(p["x"], config, control=control)
    print(f"{label}: {'verified' if v['passed'] else v['rejection_stage']}", flush=True)
    return {"label": label, "design": p, "verification": v}


def audit_controls(controls, known_crossing, span, executor):
    base = model_from_parameters(span["parameters"], panel_rows=4, panel_columns=6)
    x = (*base.left_lengths, *base.bottom_lengths, *map(float, base.boundary_sectors.ravel()))
    signs = (-1,)*11
    legacy = build_model(x, replace(layout_configs(6)[0], boundary_signs=signs))
    span_point = {"x": x, "boundary_signs": signs, "interior_signs": legacy.interior_signs,
                  "rotation_signs": legacy.crease_signature(legacy.fold(np.pi/2))}
    jobs = [(f"saved_{name}_{int(100*floor)}", 4, p["design"], floor, None) for (name, floor),p in controls.items()]
    # The saved B2 winner is identical at both floors. Its 50% replay also passes 45%.
    jobs = [j for j in jobs if j[0] != "saved_B2_45"]
    jobs += [("known_B7_crossing",4,known_crossing,None,"B7_crossing"),
             ("saved_46_span",6,span_point,None,None)]
    replay = {r["label"]: r for r in executor.map(replay_job, jobs)}
    replay["saved_B2_45"] = replay["saved_B2_50"]
    for (name,floor), p in controls.items():
        v = replay[f"saved_{name}_{int(100*floor)}"]["verification"]
        if not v["passed"] or verification_outcome(v) != p["published_verification"]:
            raise RuntimeError(f"{name} at {floor:g} did not reproduce its saved verification outcome")
        np.testing.assert_allclose(list(measurements(v).values()), list(p["published"].values()), rtol=0, atol=1e-8)
    crossing = replay["known_B7_crossing"]["verification"]
    if crossing["passed"] or crossing["control_witness"]["classification"] != "interior_crossing":
        raise RuntimeError("Known crossing did not retain its rejection")
    v = replay["saved_46_span"]["verification"]
    if not v["passed"]:
        raise RuntimeError("4×6 saved span-only control did not verify")
    np.testing.assert_allclose(measurements(v)["footprint_cm2"], CM**2*span["folded_footprint"], atol=1e-8, rtol=0)
    precise = [PreciseMesh(x, legacy, digits) for digits in PRECISIONS]
    errors = []
    for g in (0., .15, np.pi/2, np.deg2rad(179.91773), np.pi):
        a = base.fold(g)
        b = legacy.fold(g)
        reports, offsets = [], []
        for m in precise:
            folded, gap = m.fold(g)
            check = m.motion_record(g, folded, gap)
            if not check["passed"]:
                raise RuntimeError("Precision path failed the 4×6 control")
            offsets.append(float(np.max(np.abs(float_vertices(folded)-b))))
            reports.append(check)
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)
        assert max(offsets) < 1e-10
        errors.append({"gamma_radians":g, "legacy_vs_general":float(np.max(np.abs(a-b))),
                       "precision_errors":offsets, "precise_motion":reports})
    replay["saved_46_span"]["geometry_replay"] = errors
    return replay


def extend_two_columns(point, insert):
    """Repeat an interior two-column motif and move the terminal corner."""
    x = np.asarray(point["x"])
    lengths = np.insert(x[4:8], insert, x[4+insert-2:4+insert])
    lengths = np.clip(lengths*sum(x[4:8])/sum(lengths), .5, 2.)
    sectors = x[18:].reshape(4, 2)
    extended = np.concatenate((sectors[:insert], sectors[insert-2:insert], sectors[insert:]))
    signs = tuple(point["boundary_signs"])
    bottom = signs[5:]
    return {"x": (*map(float,x[:4]), *map(float,lengths), *map(float,x[8:18]), *map(float,extended.ravel())),
            "boundary_signs": signs[:5]+bottom[:insert]+bottom[insert-2:insert]+bottom[insert:],
            "insert_after": insert}


def measure_seed(job):
    p, columns = job
    base = layout_configs(columns)[0]
    cfg = replace(base, boundary_signs=tuple(p["boundary_signs"]))
    row = evaluate_design(p["x"], cfg)
    if not row["geometry_valid"]:
        return {**p, "failure": row["failure_reason"]}
    m = row["measurements"]
    return {**p, "interior_signs": m["interior_signs"], "rotation_signs": m["rotation_signs"],
            "engineering_violation": row["max_normalized_violation"], "footprint": m["folded"]["projected_rectangle_area"],
            "solve_grid_coverage": min(s["coverage"] for s in m["deployment_samples"]), "failure": None}


def rectangular_pilot(replay, executor):
    span = replay["saved_46_span"]["design"]
    names = ("saved_A_45", "saved_A_50", "saved_B2_50")
    lifted = [{"source": name, **extend_two_columns(replay[name]["design"], i)} for name in names for i in (2, 3)]
    evaluated = list(executor.map(measure_seed, [(p, 6) for p in lifted]))
    sources = [{"source":"span_control", **span}, *lifted]
    setups = {tuple(p["boundary_signs"]) for p in sources}
    for mask in range(1,8):
        setups.add(tuple(1 if 1 <= i <= 3 and (mask & (1 << (i-1))) else -1 for i in range(11)))
    # A few mixed assignments vary bottom as well as left boundary signs.
    for flip in ((3,7),(3,9),(2,7),(1,9),(3,6,8)):
        setups.add(tuple(1 if i in flip else -1 for i in range(11)))
    draws = qmc.Sobol(d=32, scramble=True, seed=PILOT_SEED).random_base2(5)
    assert len(draws) == PILOT_POINTS_PER_ASSIGNMENT
    jobs = []
    lo, hi = np.asarray(layout_configs(6)[0].bounds).T
    for signs in sorted(setups):
        for i,u in enumerate(draws):
            center=sources[i%len(sources)]
            perturbation = np.r_[np.full(10, (.02,.08,.17,.28)[i//8]),
                                 np.full(22,np.deg2rad((.25,1.25,3.,7.)[i//8]))]
            x=np.clip(np.asarray(center["x"])+perturbation*(2*u-1),lo,hi)
            jobs.append(({"x":tuple(map(float,x)), "boundary_signs":signs, "source":center["source"], "pilot_index":i},6))
    trials = list(executor.map(measure_seed, jobs, chunksize=4))
    groups = {}
    for p in [measure_seed((sources[0],6)),*evaluated,*trials]:
        if p["failure"] is None:
            groups.setdefault(mode_key(p),[]).append(p)
    history = mode_key(span)
    ranked = sorted((k for k in groups if k != history and 0 not in k[1]),
                    key=lambda k:min(seed_score(p,.50) for p in groups[k]))
    # Two leading modes plus one diverse promising hinge pattern.
    picks = ranked[:2]
    if len(ranked)>2:
        picks.append(max(ranked[2:12],key=lambda k:min(sum(a!=b for a,b in zip(k[1],p[1],strict=True)) for p in picks)))
    print(f"4×6 pilot: {len(trials)} draws, {len(groups)} mode signatures, {len(picks)} alternates selected",flush=True)
    return {"lifted":evaluated,"trials":trials,"modes_observed":len(groups)}, [groups[k] for k in [history,*picks]]
