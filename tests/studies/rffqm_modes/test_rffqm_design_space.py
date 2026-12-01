from dataclasses import replace
import json

import numpy as np
import pytest

from folding_demo.studies.miura import benchmark, final_baseline_audit
from folding_demo.adapter import MiuraDemo, miura_boundaries
from folding_demo.checks import validate_demo
from folding_demo.evaluate import evaluate_design, model_from_parameters, parameters_dict, parameters_vector
from folding_demo.geometry import projected_dimensions
from folding_demo.optimize import EvaluationCache
from folding_demo.studies.rffqm_modes.rffqm_design_space import configs, paired_family_starts, rebuild_check


A = (.9, 1., 1., .1)
ANGLES = (0, np.pi / 2, np.deg2rad(179.91773), np.pi)


@pytest.mark.parametrize("family", ["B", "C", "D"])
def test_zero_controls_exactly_recover_one_adjustment(family):
    base, _ = configs("A")
    config, _ = configs(family)
    x = A + (0.,) * (len(config.variable_names) - len(A))
    evaluation = evaluate_design(x, config)
    assert evaluation["measurements"] == evaluate_design(A, base)["measurements"]
    old = MiuraDemo(*A)
    new = model_from_parameters(evaluation["parameters"])
    np.testing.assert_array_equal(old.faces, new.faces)
    np.testing.assert_array_equal(old.flat_vertices, new.flat_vertices)
    for gamma in ANGLES:
        np.testing.assert_array_equal(old.fold(gamma), new.fold(gamma))
        assert projected_dimensions(old.fold(gamma)) == projected_dimensions(new.fold(gamma))


def test_boundary_controls_change_only_intended_entries_and_meshes():
    delta2 = .03
    s, t = .04, -.12
    base = miura_boundaries(*A, delta2, 0., 0., 4, 4)
    left, bottom, left_angles, bottom_angles = miura_boundaries(*A, delta2, s, t, 4, 4)
    np.testing.assert_array_equal(left, base[0])
    np.testing.assert_array_equal(left_angles, base[2])
    np.testing.assert_array_equal(bottom, A[1] * np.array([1 + t, 1 + t, 1 - t, 1 - t]))
    assert bottom.sum() == pytest.approx(base[1].sum())
    angle_change = np.zeros((2, 4))
    angle_change[:, 1] = (s, -s)
    np.testing.assert_allclose(bottom_angles - base[3], angle_change, rtol=0, atol=1e-15)
    simple = MiuraDemo(*A)
    for split, redistribution in ((s, 0.), (0., t), (s, t)):
        model = MiuraDemo(*A, s=split, t=redistribution)
        assert not np.allclose(simple.flat_vertices, model.flat_vertices)
        assert not np.allclose(simple.fold(np.pi / 2), model.fold(np.pi / 2))
        check = validate_demo(model)
        assert check["angle_count"] == 19
        assert check["upstream_interior_agreement"]["passed"]


def test_split_limits_apply_to_both_offsets_and_incompatibility_is_counted():
    original, _ = configs("D")
    angle_limit = np.deg2rad(15.)
    e = evaluate_design((*A[:3], .20, .11, -.12), original)
    assert e["geometry_valid"] and not e["numerically_feasible"]
    assert e["constraint_margins"]["delta_plus_s_upper"] == pytest.approx(angle_limit - .31)
    assert e["constraint_margins"]["delta_minus_s_upper"] == pytest.approx(angle_limit - .09)
    # Both total offsets are in range. Marching gives a negative internal edge.
    incompatible = (.7738669937685708, .6359473099278354, .5779722471397066,
                    -.09169700727336004, -.0704240556815976, -.1302012455010071)
    cache = EvaluationCache(original)
    failed = cache(incompatible)
    assert not failed["geometry_valid"]
    assert "non-positive crease line" in failed["failure_reason"]
    assert cache(incompatible) is failed
    assert cache.counts()["geometry_failures"] == 1
    assert cache.counts()["distinct_design_evaluations"] == 1


def test_saved_controls_reach_dense_deployment_path_and_both_screens(monkeypatch):
    original, _ = configs("D")
    original = replace(original, min_width=1., min_length=1., max_material_area=16.)
    x = (*A, .04, -.12)
    saved = json.loads(json.dumps(parameters_dict(x, original.variable_names)))
    x = parameters_vector(saved, original.variable_names)
    reference = MiuraDemo(*A, s=x[-2], t=x[-1])
    np.testing.assert_array_equal(model_from_parameters(saved).flat_vertices, reference.flat_vertices)
    screened = []

    def track(screen):
        def wrapped(model, *args, **kwargs):
            assert (model.s, model.t) == x[-2:]
            np.testing.assert_array_equal(model.flat_vertices, reference.flat_vertices)
            result = screen(model, *args, **kwargs)
            screened.append(result["states_requested"])
            return result
        return wrapped

    monkeypatch.setattr(benchmark, "screen_model", track(benchmark.screen_model))
    monkeypatch.setattr(final_baseline_audit, "screen_model", track(final_baseline_audit.screen_model))
    result = rebuild_check(x, original)
    check = result["original_verification"]
    assert check["original_evaluation"]["parameters"] == saved
    assert check["dense_deployment"]["samples_successfully_checked"] == 401
    nominal = check["dense_deployment"]["states"][200]
    assert nominal["deployed_width"] == projected_dimensions(reference.fold(np.pi / 2))["projected_width"]
    assert check["finalist_verification"]["path_validation"]["upstream_interior_agreement"]["passed"]
    assert screened == [361, 522]


def test_sobol_starts_are_paired_and_sample_both_signs():
    starts = {family: paired_family_starts(family) for family in "ABCD"}
    assert all(len(points) == 64 for points in starts.values())
    for a, b, c, d in zip(*starts.values(), strict=True):
        assert a == b[:4] == c[:4] == d[:4]
        assert (b[-1], c[-1]) == d[-2:]
    assert {np.sign(p[4]) for p in starts["D"]} == {-1, 0, 1}
    assert {np.sign(p[5]) for p in starts["D"]} == {-1, 0, 1}
