"""Target sampled blocker pairs and independently rescreen repaired folds."""

from collections import Counter, defaultdict
from dataclasses import asdict

import numpy as np

from folding_demo.collisions import COLLISION_TYPES
from folding_demo.evaluate import build_model
from folding_demo.studies.miura.final_baseline_audit import NEAR_GAMMAS
from folding_demo.geometry import GeometryError
from .rffqm_alternate_inputs import PILOT_GAMMAS, crossing_events, raw_screens
from .rffqm_boundary_followup import config_for
from .rffqm_layout_transfer_inputs import layout_configs
from folding_demo.rffqm_panel_separation import PanelSeparationConfig
from folding_demo.rffqm_refined_verification import PreciseScreenModel, check_screen, inspect_path, precise_models, verify_refined
from folding_demo.screen_collisions import GAMMAS, screen_model

TARGETS_PER_ROUND = 8
REPAIR_ROUNDS = 2


def repair_config(guarded, samples):
    return PanelSeparationConfig(**asdict(guarded), separation_samples=tuple(samples))


def candidate_screen(point):
    config = config_for(point, layout_configs(6)[0])
    model = build_model(point["x"], config)
    raw = screen_model(model, angles=PILOT_GAMMAS)
    events = crossing_events([raw])
    info = {"status":raw["status"], "pairs":len({tuple(e["panel_ids"]) for e in events}),
            "events":len(events), "inconclusive":raw["counts_by_event_type"]["inconclusive"],
            "first_flag":raw["first_flagged_event"],
            "failures":raw["fold_or_geometry_failures"]}
    return {**point,"sample_screen":info}


def acceptable_target(e, faces):
    i,j = e["panel_ids"]
    return e["gamma_radians"] < np.pi and not np.intersect1d(faces[i], faces[j]).size


def choose_targets(records, previous, faces, recurrence=(), limit=TARGETS_PER_ROUND):
    """Prefer repeated crossing pairs and add states that have not been imposed."""
    previous = set(map(tuple,previous))
    repeated = Counter({tuple(r["pair"]):r["rejects_with_crossing"] for r in recurrence})
    events = defaultdict(set)
    earliest = {}
    for e in records:
        if acceptable_target(e, faces):
            pair = tuple(e["panel_ids"])
            g = e["gamma_radians"]
            earliest[pair] = min(earliest.get(pair,g),g)
            if (g,*pair) not in previous:
                events[pair].add(g)
    pairs = sorted(events,key=lambda p: (any(tuple(t[1:])==p for t in previous),
                  -repeated[p],earliest[p],-len(events[p]),p))
    # Spread a round across pairs before taking a second activation per pair.
    first = [(min(events[p]), *p) for p in pairs]
    late = [(max(events[p]), *p) for p in pairs if len(events[p])>1]
    return tuple((first+late)[:limit])


def verified_crossings(record):
    v = record["verification"]
    events = crossing_events(raw_screens(v))
    for stage in ("standard","near","additional_collision"):
        screen = v.get(stage)
        for pair in ((screen or {}).get("independent") or {}).get("events",[]):
            events.extend(r for r in pair["independent_checks"] if r["classification"] in COLLISION_TYPES)
    return events


def check_additional_states(v, point, original, angles):
    """Extend a passing verification to activations outside both standard grids."""
    prior = {*map(float,GAMMAS),*map(float,NEAR_GAMMAS)}
    extra = sorted(set(angles)-prior)
    if v["passed"] and extra:
        try:
            model = build_model(point["x"],original)
            cache = {}
            meshes = precise_models(point["x"],model) if v["precision_path"] else []
            checked = PreciseScreenModel(model,meshes[-1],cache) if meshes else model
            raw = screen_model(checked,angles=extra)
            if raw["status"]=="inconclusive" and not meshes:
                meshes = precise_models(point["x"],model)
                path = inspect_path(model,meshes,cache,original.rotation_signs)
                v["additional_precision_path"] = path
                if path["passed"]:
                    checked = PreciseScreenModel(model,meshes[-1],cache)
                    raw = screen_model(checked,angles=extra)
                else:
                    meshes = []
            # With unresolved motion, do not use precision to clear contact flags.
            if not meshes and raw["status"]=="inconclusive":
                extra_result={"raw":raw,"status":"inconclusive","passed":False,"independent":None}
            else:
                extra_result=check_screen(checked,meshes,cache,extra,previous=raw)
        except GeometryError as error:
            extra_result={"raw":{},"status":"inconclusive","passed":False,"reason":str(error)}
        v["additional_collision"] = extra_result
        if not extra_result["passed"]:
            v.update(passed=False,rejection_stage="additional_collision")
    return extra


def verify_job(job):
    label, point, floor, targets = job
    original = config_for(point, layout_configs(6,floor)[0])
    v = verify_refined(point["x"],original)
    extra = check_additional_states(v,point,original,(t[0] for t in targets))
    record = {"label":label,"design":point,"verification":v,"additional_activations":extra}
    print(f"{label}: {'verified' if v['passed'] else v['rejection_stage']}",flush=True)
    return record
