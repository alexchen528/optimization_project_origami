"""Pinned 4×6 transfer data, control replays and sparse pilot ranking."""

from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.collisions import COLLISION_TYPES, classify_panel_pair
from folding_demo.evaluate import build_model
from .rffqm_boundary_followup import config_for, mode_key
from .rffqm_layout_transfer_inputs import layout_configs, measurements, replay_job
from folding_demo.rffqm_panel_separation import signed_separation
from folding_demo.rffqm_precise_contacts import compare_pair
from folding_demo.rffqm_refined_verification import precise_models
from folding_demo.screen_collisions import screen_model

REVISION = "9cd3626942ba4f8e981a234bafdb4ffdd71acb5a"
SOURCE = Path("outputs/rffqm_layout_transfer/verification.json.gz")
PILOT_GAMMAS = tuple(np.deg2rad([*range(0, 166, 15), 170, 175, 178, 179.5,
                                 179.9, 179.95, 179.961, 179.98, 179.99, 179.999, 180]))
PILOT_PER_MODE = 3
CONTROL_ANGLE = float(np.deg2rad(179.961))
CONTROL_PAIR = (2, 20)


def read_archive():
    raw = (REPOSITORY_ROOT/SOURCE).read_bytes()
    pin = subprocess.check_output(["git", "show", f"{REVISION}:{SOURCE.as_posix()}"], cwd=REPOSITORY_ROOT)
    if pin != raw:
        raise ValueError("Transfer archive differs from the pinned revision")
    data = json.loads(gzip.decompress(raw))
    cases = {c["label"]: c for c in data["cells"]}
    historical = {r["label"]: r for r in data["verified_by_mode"]["4x6_A"]}
    controls = [historical[cases[f"4x6_A_{floor}"]["winner"]] for floor in (45, 50)]
    rejects = cases["4x6_T2_45"]["checks"]
    pilots = [p for p in data["pilot"]["trials"] if p["failure"] is None and 0 not in p["rotation_signs"]]
    return controls, rejects, pilots, {"archive": str(SOURCE), "revision": REVISION,
                                        "sha256": hashlib.sha256(raw).hexdigest()}


def raw_screens(v):
    final = v["legacy"]["original_verification"]["finalist_verification"]
    standard = v["standard"]["raw"] if v["standard"] else (final or {}).get("collision_screen")
    near = v["near"]["raw"] if v["near"] else v["legacy"]["near_closure"]
    extra = v.get("additional_collision")
    return [s for s in (standard, near, extra["raw"] if extra else None) if s and "flagged_events" in s]


def crossing_events(screens):
    return [e for s in screens for e in s["flagged_events"] if e["classification"] in COLLISION_TYPES]


def rejection_inventory(rejects):
    by_candidate, recurrence = [], Counter()
    for r in rejects:
        events = crossing_events(raw_screens(r["verification"]))
        counts = Counter(tuple(e["panel_ids"]) for e in events)
        recurrence.update(counts.keys())
        by_candidate.append({"label": r["label"], "first_confirmed": min(
            events, key=lambda e:e["gamma_radians"], default=None),
            "pairs": [{"pair": pair, "events": n} for pair,n in sorted(counts.items())]})
    return {"by_candidate": by_candidate, "pairs": [
        {"pair": pair, "rejects_with_crossing": count} for pair,count in sorted(
            recurrence.items(), key=lambda item:(-item[1], item[0]))]}


def pair_control(record):
    p = record["design"]
    model = build_model(p["x"], config_for(p, layout_configs(6)[0]))
    i,j = CONTROL_PAIR
    v = model.fold(CONTROL_ANGLE)
    flat = model.flat_vertices
    diameter = float(np.linalg.norm(flat[:, None] - flat[None, :], axis=2).max())
    pair = classify_panel_pair(v, model.faces[i], model.faces[j], CONTROL_ANGLE, diameter)
    independent = compare_pair(precise_models(p["x"],model), CONTROL_ANGLE,i,j,{})
    return {"score":signed_separation(v[model.faces[i]],v[model.faces[j]]), "diameter":diameter,
            "classification":pair, "independent":independent}


def audit_controls(controls, rejects, executor):
    jobs = [(f"historical_{floor}",6,p["design"],floor/100,None)
            for p,floor in zip(controls,(45,50),strict=True)]
    jobs.append(("archived_T2_best",6,rejects[0]["design"],.45,None))
    historical45, historical50, t2 = executor.map(replay_job, jobs)
    for saved, new in zip(controls, (historical45,historical50), strict=True):
        assert new["verification"]["passed"], f"Failed control {new['label']}"
        np.testing.assert_allclose(list(measurements(new["verification"]).values()),
                                   list(measurements(saved["verification"]).values()), rtol=0, atol=1e-8)
    events = crossing_events(raw_screens(t2["verification"]))
    assert not t2["verification"]["passed"]
    assert any(tuple(e["panel_ids"])==CONTROL_PAIR and abs(e["gamma_radians"]-CONTROL_ANGLE)<1e-12 for e in events)
    check = dict(zip(("historical", "rejected_T2"), executor.map(pair_control,(historical45,t2)), strict=True))
    for label, sign, expected in (("historical",1,"disjoint"),("rejected_T2",-1,"interior_crossing")):
        r = check[label]
        if not (sign*r["score"]>0 and r["classification"]["classification"]==expected
                and r["independent"]["classification"]==expected):
            raise RuntimeError(f"Could not validate repair score on {label}")
    return {"historical": [historical45,historical50], "T2": t2, "separation_check": check,
            "archived_rejections": rejection_inventory(rejects)}


def sparse_pilot_job(p):
    cfg = config_for(p,layout_configs(6)[0])
    model = build_model(p["x"],cfg)
    s = screen_model(model,angles=PILOT_GAMMAS)
    return {**p, "sparse_path": {"status":s["status"],
            "confirmed_pairs":len({tuple(e["panel_ids"]) for e in crossing_events([s])}),
            "confirmed_events":len(crossing_events([s])),
            "flagged_events":len(s["flagged_events"]),
            "geometry_failures":len(s["fold_or_geometry_failures"])}}


def path_priority(p):
    s = p["sparse_path"]
    # Engineering violations above 3% move behind near-limit seeds. Among
    # near-limit seeds prefer the paths with the fewest distinct crossings.
    return (p["engineering_violation"] > .03, s["geometry_failures"], s["confirmed_pairs"],
            s["flagged_events"], p["engineering_violation"], -p["solve_grid_coverage"])


def select_modes(pilots, controls, rejects, executor):
    historical, t2 = mode_key(controls[0]["design"]), mode_key(rejects[0]["design"])
    grouped = defaultdict(list)
    for p in pilots:
        if mode_key(p)[1]!=historical[1]:
            grouped[mode_key(p)].append(p)
    entrants = [p for g in grouped.values() for p in sorted(
        g,key=lambda p:p["engineering_violation"])[:PILOT_PER_MODE]]
    screened = list(executor.map(sparse_pilot_job,entrants,chunksize=2))
    ranked_by_mode = defaultdict(list)
    for p in sorted(screened,key=path_priority):
        ranked_by_mode[mode_key(p)].append(p)
    winners = []
    for k in ranked_by_mode:
        if k[1]!=t2[1] and all(k[1]!=old[1] for old in winners):
            winners.append(k)
        if len(winners)==2:
            break
    modes = []
    for name, k in zip(("T2","P1","P2"), (t2,*winners),strict=True):
        best = ranked_by_mode[k]
        # Preserve the independent 4×6 pilot origins, with an archive point
        # available specifically for T2 repair and one additional diverse seed.
        rest = sorted(grouped[k],key=lambda p:p["engineering_violation"])
        modes.append({"id":name,"columns":6,"seeds":[*best,*rest]})
    return modes, screened
