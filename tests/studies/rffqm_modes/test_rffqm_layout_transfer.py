import json

import numpy as np
import pytest

from folding_demo.studies.rffqm_modes import rffqm_layout_transfer as study
from folding_demo.adapter import boundary_vertices
from folding_demo.studies.miura.benchmark import collision_screen_passed
from folding_demo.evaluate import build_model, evaluate_design, model_from_parameters, parameters_vector
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import (
    SWEEP_SOURCE, extend_two_columns, layout_configs, load_inputs, measure_seed,
)
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh, float_vertices
from folding_demo.rffqm_refined_verification import check_screen
from folding_demo.near_closure_creases import interior_creases


@pytest.fixture(scope="module")
def span_control():
    saved = json.loads(SWEEP_SOURCE.read_text())
    c = next(c for c in saved["cases"] if c["panel_rows"] == 4 and c["panel_columns"] == 6
             and c["minimum_width_cm"] == 40 and c["activation_half_width_degrees"] == 5
             and c["family"] == "uniform")
    baseline = model_from_parameters(c["winner"]["parameters"], panel_rows=4, panel_columns=6)
    x = (*baseline.left_lengths, *baseline.bottom_lengths, *baseline.boundary_sectors.ravel())
    original, _ = layout_configs(6)
    return baseline, x, original


def test_rectangular_fast_and_precision_geometry_match_saved_span_control(span_control):
    baseline, x, original = span_control
    model = build_model(x, original)
    assert boundary_vertices(4,6) == tuple([(r,0) for r in range(5)]+[(0,c) for c in range(1,7)])
    assert len(x) == 32 and len(model.faces) == 24 and len(model.flat_vertices) == 35
    assert model.interior_signs == (-1,)*15
    assert len(interior_creases(model.faces)) == 38
    motion = model.check_signed_motion()
    assert motion["input_edge_ids"] == (7, 8)
    assert all(row["measured_input_radians"] == pytest.approx(-np.deg2rad(row["gamma_degrees"]), abs=1e-10)
               for row in motion["samples"])
    mesh = PreciseMesh(x, model, PRECISIONS[0])
    for gamma in (0., np.pi/2, np.deg2rad(179.91773), np.pi):
        precise, gap = mesh.fold(gamma)
        assert mesh.motion_record(gamma, precise, gap)["passed"]
        np.testing.assert_allclose(float_vertices(precise), model.fold(gamma), rtol=0, atol=1e-10)
        np.testing.assert_array_equal(model.fold(gamma), baseline.fold(gamma))
    row = evaluate_design(x, original)
    params = row["parameters"]
    assert parameters_vector(params) == tuple(x)
    np.testing.assert_array_equal(model_from_parameters(params).faces, model.faces)
    assert row["measurements"]["folded"]["projected_rectangle_area"]*100 == pytest.approx(93.55544091375)


def test_rectangular_screen_checks_all_276_pairs_and_panel_limits(span_control):
    _, x, original = span_control
    model = build_model(x, original)
    grid = (0., np.pi/2, np.pi)
    screen = check_screen(model, (), {}, grid)
    assert screen["passed"]
    assert collision_screen_passed(screen["raw"], 24, expected_states=3)
    assert screen["raw"]["unordered_panel_pairs_per_state"] == 276
    assert screen["raw"]["total_pair_checks"] == 828
    _, guarded = layout_configs(6,.50)
    assert guarded.coverage_target == original.coverage_target == (4.,3.)
    assert guarded.min_coverage > .50
    assert guarded.max_material_area < original.max_material_area
    assert 100*original.max_material_area == pytest.approx(1048.379401448461, abs=1e-12)
    assert guarded.enforce_panel_limits
    row = evaluate_design(x, guarded)
    assert len([k for k in row["constraint_margins"] if k.startswith("panel_")]) == 384


def test_rectangular_extension_preserves_boundary_order_and_remarches():
    controls, *_ = load_inputs()
    p = controls["B2",.5]["design"]
    original = np.asarray(p["x"][18:]).reshape(4,2)
    for i in (2,3):
        lift = extend_two_columns(p,i)
        sectors = np.asarray(lift["x"][20:]).reshape(6,2)
        np.testing.assert_array_equal(sectors[i:i+2], original[i-2:i])
        np.testing.assert_array_equal(sectors[-1],original[-1])
        assert len(lift["boundary_signs"]) == 11
        result = measure_seed((lift,6))
        assert result["failure"] or len(result["rotation_signs"]) == 38


def test_evaluation_batches_replenish_short_runs(monkeypatch):
    from concurrent.futures import ThreadPoolExecutor

    case = {"budget":8,"max_attempts":8,"label":"test","attempts":[],"runs":[],"keys":set(),"pool":{}}

    def start(state):
        i = len(state["attempts"])+1
        design = {"x":(float(i),),"boundary_signs":(-1,)}
        state["attempts"].append({"id":i,"design":design,"kind":"independent_sobol"})
        return design, None

    def solve(job):
        _, i, _, _, limit = job
        used = min(limit,2)
        return {}, [{"counts":{"distinct_design_evaluations":used}}], {(i,j) for j in range(used)}

    monkeypatch.setattr(study,"EVALUATIONS_PER_START",4)
    monkeypatch.setattr(study,"next_start",start)
    monkeypatch.setattr(study,"search_job",solve)
    with ThreadPoolExecutor() as executor:
        study.fill_budgets([case],executor)
    assert [r["evaluation_limit"] for r in case["runs"]] == [4,4,4,2]
    assert study.search_count(case) == 8
