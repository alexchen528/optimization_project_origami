"""Conservative independent precision escalation for RFFQM and Miura families."""

from dataclasses import replace

import mpmath as mp
import numpy as np

from .adapter import RFFQM
from folding_demo.studies.miura.benchmark import collision_screen_passed
from .checks import CHECK_ANGLES
from .collisions import COLLISION_TYPES
from .deployment import check_deployment_window
from .evaluate import build_model, evaluate_design
from folding_demo.studies.miura.final_baseline_audit import NEAR_GAMMAS, audit_check
from .geometry import GeometryError, TOLERANCE, panel_distances, panel_planarity
from .near_closure_creases import interior_creases, measure_rotations
from .rffqm_precise_contacts import adjudicate, compare_pair
from .rffqm_precision import PRECISIONS, PreciseArccosRFFQM, PreciseMesh, float_vertices
from .screen_collisions import GAMMAS, screen_model


UPSTREAM_ANGLES = (.15, .7, np.pi/2, 2.8)
SIGNED_ANGLES = tuple(map(np.deg2rad, (45., 90., 135.)))


def precise_models(x, model, config=None):
    names = None if config is None else config.variable_names
    return [PreciseMesh(x, model, digits, variable_names=names) for digits in PRECISIONS]


def inspect_path(model, meshes, cache, prescribed_signs, *, require_original_agreement=False):
    """Go beyond coordinate agreement by checking the independent physical motion."""
    flat_scale = panel_distances(model.flat_vertices, model.faces)[:, 4:].max()
    original = RFFQM(model._engine.initial_dots.copy(), sigmas=model._engine.sigmas.copy())
    reevaluated = PreciseArccosRFFQM(model._engine.initial_dots.copy(), sigmas=model._engine.sigmas.copy())
    creases = interior_creases(model.faces)
    initial = panel_distances(model.flat_vertices, model.faces)
    records = []
    for gamma in sorted(set(CHECK_ANGLES) | set(UPSTREAM_ANGLES) | set(SIGNED_ANGLES)):
        row = {"gamma_radians": gamma, "gamma_degrees": float(np.rad2deg(gamma))}
        hp, error = [], []
        for mesh in meshes:
            v, closure = mesh.fold(gamma)
            cache[mesh.digits, gamma] = v
            hp.append(mesh.motion_record(gamma, v, closure))
            error.append(v)
        with mp.workdps(PRECISIONS[-1]):
            digits_delta = max(abs(x-y) for a, b in zip(*error, strict=True) for x, y in zip(a, b, strict=True))
        row["max_coordinate_difference_between_precisions"] = float(digits_delta)
        row["precision_states"] = hp
        vertices = model.fold(gamma)
        rigid = abs(panel_distances(vertices, model.faces)/initial-1)
        planar = panel_planarity(vertices, model.faces)
        row["double_rigidity"] = {"edge_error": float(rigid[:, :4].max()), "diagonal_error": float(rigid[:, 4:].max()),
                                  "worst_panel": int(np.unravel_index(rigid.argmax(), rigid.shape)[0]),
                                  "planarity_error": float(planar.max()), "worst_planarity_panel": int(planar.argmax())}
        precise = float_vertices(error[-1])
        row["stable_vs_independent_scaled"] = float(np.max(abs(vertices-precise))/flat_scale)
        if gamma in SIGNED_ANGLES:
            measured, _ = measure_rotations(vertices, model.faces, creases)
            difference = measured-np.array(hp[-1]["signed_rotations_radians"])
            difference = abs(np.arctan2(np.sin(difference), np.cos(difference)))
            index = int(difference.argmax())
            row["double_signed_rotation_difference"] = {"crease": creases[index].vertices,
                                                        "radians": float(difference[index])}
        if gamma in UPSTREAM_ANGLES:
            with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                raw = original.set_gamma(gamma, should_center=False).dots.T
            try:
                with mp.workdps(PRECISIONS[-1]):
                    corrected = reevaluated.set_gamma(gamma, should_center=False).dots.T
                corrected = (corrected-model.origin) @ model.basis
                revised = float(np.max(abs(corrected-vertices))/flat_scale)
            except (ValueError, ZeroDivisionError, TypeError) as exc:
                row["arccos_recomputation_error"] = str(exc)
                revised = None
            raw = (raw-model.origin) @ model.basis
            old = float(np.max(abs(raw-vertices))/flat_scale) if np.isfinite(raw).all() else None
            row.update(upstream_vs_stable_scaled=old, precise_arccos_vs_stable_scaled=revised)
        records.append(row)
    checks = [s for row in records for s in row["precision_states"]]
    mode = tuple(np.sign(next(r for r in records if r["gamma_radians"] == np.pi/2)
                         ["precision_states"][-1]["signed_rotations_radians"]))
    agreement = max(r["max_coordinate_difference_between_precisions"] for r in records) <= 1e-30
    arcs = [r for r in records if "precise_arccos_vs_stable_scaled" in r]
    isolated = all(r["precise_arccos_vs_stable_scaled"] is not None
                   and r["precise_arccos_vs_stable_scaled"] <= TOLERANCE for r in arcs)
    same_motion = max(r["stable_vs_independent_scaled"] for r in records) <= TOLERANCE
    return {"passed": agreement and (same_motion or not require_original_agreement)
                      and all(s["passed"] for s in checks) and mode == prescribed_signs and isolated,
            "precision_agreement": agreement, "isolated_arccos_arithmetic": isolated,
            "original_motion_agreement": same_motion,
            "original_motion_agreement_required": require_original_agreement,
            "boundary_reconstructions": [dict(digits=m.digits, flat_agreement_scaled=m.flat_agreement_scaled,
                                                **m.seed_record) for m in meshes],
            "original_arccos_limit_exceeded": any(r["upstream_vs_stable_scaled"] is None
                                                 or r["upstream_vs_stable_scaled"] > TOLERANCE for r in arcs),
            "mode_matches": mode == prescribed_signs, "independent_mode": list(map(int, mode)),
            "hinge_cycle_residuals": [m.hinge_cycle_residual for m in meshes], "states": records}


class PreciseScreenModel:
    """Feed the existing geometry, coverage, and collision screens exact-input folds."""

    def __init__(self, double, mesh, cache):
        self.mesh, self.cache = mesh, cache
        self.faces = double.faces
        self.panel_columns = double.panel_columns
        self.panel_rows = double.panel_rows
        self.flat_vertices = float_vertices(mesh.flat)
        self.interior_signs = mesh.interior_signs
        self.has_independent_lengths = self.has_sector_offsets = True
        self.crease_signature = lambda vertices: tuple(map(int, np.sign(
            measure_rotations(vertices, self.faces, interior_creases(self.faces))[0])))

    def fold(self, gamma):
        key = self.mesh.digits, gamma
        if key not in self.cache:
            self.cache[key] = self.mesh.fold(gamma)[0]
        return float_vertices(self.cache[key])


def check_screen(model, meshes, cache, grid, previous=None):
    raw = previous if previous is not None else screen_model(model, angles=grid)
    raw = {k: v for k, v in raw.items() if k != "states"}
    passed = collision_screen_passed(raw, len(model.faces), expected_states=len(grid))
    precise = None
    if (raw["status"] == "inconclusive" and raw["flagged_events"]
            and not raw["has_unexpected_contact"] and not raw["has_confirmed_collision"]):
        precise = adjudicate(meshes, raw, cache)
        passed = (precise["passed"] and raw["states_requested"] == len(grid)
                  and raw["states_pair_checks_complete"] == len(grid)
                  and raw["total_pair_checks"] == len(grid)*len(model.faces)*(len(model.faces)-1)//2)
    return {"passed": passed, "status": precise["status"] if precise else raw["status"],
            "raw": raw, "independent": precise}


def verify_refined(x, original, *, control=None, force_precision=False):
    original = replace(original, coverage_target=(4., 3.))
    legacy = audit_check(x, original, 5., featured=not hasattr(original, "boundary_signs"))
    stage = legacy["original_verification"]
    result = {"x": x, "legacy": legacy, "passed": legacy["passed"], "precision_path": None,
              "standard": None, "near": None, "rejection_stage": legacy["rejection_stage"]}
    result["evaluation"] = stage["original_evaluation"]
    result["dense_deployment"] = stage["dense_deployment"]
    finalist = stage["finalist_verification"]
    if finalist is None:
        return result
    standard = finalist["collision_screen"]
    result["stage_reached"] = "path" if standard is None else "standard"
    if legacy["near_closure"]:
        result["stage_reached"] = "near"
    if legacy["passed"] and control is None and not force_precision:
        return result
    # Definitive crossings or unexpected contacts remain rejections. A known
    # crossing is also independently checked as the negative control.
    definitive = standard and (standard["has_confirmed_collision"] or standard["has_unexpected_contact"])
    if definitive and control != "B7_crossing":
        return result
    result["passed"] = False
    cache = {}
    try:
        model = build_model(x, original)
        meshes = precise_models(x, model, original)
        prescribed = getattr(original, "rotation_signs", None)
        if prescribed is None:
            prescribed = tuple(map(int, np.sign(measure_rotations(
                model.fold(np.pi/2), model.faces, interior_creases(model.faces))[0])))
        result["precision_path"] = inspect_path(model, meshes, cache, prescribed,
                                                require_original_agreement=not hasattr(original, "boundary_signs"))
        if result["precision_path"]["original_arccos_limit_exceeded"]:
            if hasattr(model, "upstream_roundoff_probe"):
                result["arccos_location_probe"] = model.upstream_roundoff_probe()
    except GeometryError as error:
        return {**result, "precision_failure": str(error)}
    if control == "B7_crossing":
        event = next(e for e in standard["flagged_events"] if e["classification"] in COLLISION_TYPES)
        witness = compare_pair(meshes, event["gamma_radians"], *event["panel_ids"], cache)
        result["control_witness"] = witness
        if witness["classification"] not in COLLISION_TYPES:
            raise RuntimeError("Independent checker did not reproduce the B7 crossing")
        return result
    if control == "passing":
        result["control_witness"] = compare_pair(meshes, np.deg2rad(179.796), 9, 13, cache)
        if not result["precision_path"]["passed"] or result["control_witness"]["classification"] != "allowed_shared_edge":
            raise RuntimeError("Independent checker did not reproduce the passing control")
        result["passed"] = legacy["passed"]
        return result
    if not result["precision_path"]["passed"]:
        return {**result, "rejection_stage": "independent_motion"}
    refined = PreciseScreenModel(model, meshes[-1], cache)
    evaluation = evaluate_design(x, original, model=refined)
    result["precision_evaluation"] = evaluation
    if (not evaluation["numerically_feasible"]
            or evaluation["measurements"]["material_area"] > original.max_material_area):
        return {**result, "rejection_stage": "independent_constraints"}
    dense = check_deployment_window(x, original, 5., model=refined)
    result["precision_deployment"] = dense
    if not dense["passed"]:
        return {**result, "rejection_stage": "independent_deployment"}
    # Keep the original classifications whenever available. If the float path
    # never got to collision checking, run the same screens on the precise mesh.
    result["evaluation"], result["dense_deployment"] = evaluation, dense
    result["standard"] = check_screen(refined, meshes, cache, GAMMAS, standard)
    result["stage_reached"] = "standard"
    if not result["standard"]["passed"]:
        return {**result, "rejection_stage": "standard_collision_screen"}
    result["near"] = check_screen(refined, meshes, cache, NEAR_GAMMAS, legacy["near_closure"])
    result["stage_reached"] = "near"
    result["passed"] = result["near"]["passed"]
    result["rejection_stage"] = None if result["passed"] else "near_closure_collision_screen"
    return result
