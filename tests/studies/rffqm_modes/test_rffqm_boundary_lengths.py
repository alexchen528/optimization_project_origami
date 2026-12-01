from dataclasses import replace
import json

import numpy as np
import pytest

from folding_demo.studies.miura import benchmark, final_baseline_audit
from folding_demo.adapter import MiuraDemo
from folding_demo.evaluate import evaluate_design, model_from_parameters, parameters_dict, parameters_vector
from folding_demo.geometry import projected_dimensions
from folding_demo.studies.rffqm_modes.rffqm_boundary_lengths import (family_configs, lift_e, load_source, nesting_checks,
                                                paired_starts, row_vector)
from folding_demo.studies.rffqm_modes.rffqm_design_space import rebuild_check


ASYMMETRIC = (.87, .89, .92, .91, .88, .89, 1.12, 1.13, 1., .1, .04)


def test_exact_inheritance_for_saved_and_nonzero_controls():
    d, _, _ = load_source()
    records = nesting_checks({"x": row_vector(d, "D")})
    assert len(records) == 2
    for record in records:
        assert record["max_vertex_errors_model_units"] == [0., 0., 0., 0.]
    d, e, f = records[1]["vectors"]
    assert d[-1] == .15 and d[-2] == .04
    assert len(set(e[1:5])) == 2
    assert f == lift_e(e)


def test_e_to_f_preserves_four_independent_bottom_lengths():
    original_e, _ = family_configs("E")
    original_f, _ = family_configs("F")
    x = (.9, *ASYMMETRIC[4:])
    e, f = evaluate_design(x, original_e), evaluate_design(lift_e(x), original_f)
    assert e["geometry_valid"]
    assert e["measurements"] == f["measurements"]
    assert f["measurements"]["analytic_material_area"] is None


def test_asymmetric_saved_lengths_reach_verification_in_engine_order(monkeypatch):
    original, _ = family_configs("F")
    original = replace(original, min_width=1., min_length=1., max_material_area=16.)
    saved = json.loads(json.dumps(parameters_dict(ASYMMETRIC, original.variable_names)))
    assert parameters_vector(saved) == ASYMMETRIC
    reference = MiuraDemo(alpha=1., delta=.1, s=.04, left_lengths=ASYMMETRIC[:4], bottom_lengths=ASYMMETRIC[4:8])
    np.testing.assert_array_equal(model_from_parameters(saved).flat_vertices, reference.flat_vertices)
    mesh = reference.flat_vertices.reshape(5, 5, 3)
    np.testing.assert_allclose(np.linalg.norm(np.diff(mesh[:, 0], axis=0), axis=1), ASYMMETRIC[:4],
                               atol=1e-14, rtol=0)
    np.testing.assert_allclose(np.linalg.norm(np.diff(mesh[0], axis=0), axis=1), ASYMMETRIC[4:8],
                               atol=1e-14, rtol=0)
    screened = []

    def track(screen):
        def wrapped(model, *args, **kwargs):
            assert model.left_lengths == ASYMMETRIC[:4]
            assert model.bottom_lengths == ASYMMETRIC[4:8]
            np.testing.assert_array_equal(model.flat_vertices, reference.flat_vertices)
            result = screen(model, *args, **kwargs)
            screened.append(result["states_requested"])
            return result
        return wrapped

    monkeypatch.setattr(benchmark, "screen_model", track(benchmark.screen_model))
    monkeypatch.setattr(final_baseline_audit, "screen_model", track(final_baseline_audit.screen_model))
    checked = rebuild_check(parameters_vector(saved), original)["original_verification"]
    assert checked["original_evaluation"]["parameters"] == saved
    dense = checked["dense_deployment"]
    assert dense["samples_successfully_checked"] == 401
    assert dense["states"][200]["deployed_width"] == projected_dimensions(reference.fold(np.pi / 2))["projected_width"]
    assert checked["finalist_verification"]["path_validation"]["upstream_interior_agreement"]["passed"]
    assert screened == [361, 522]


def test_mean_envelope_uses_each_side_and_preserves_geometry():
    original, _ = family_configs("F")
    limited, _ = family_configs("F", .25)
    x = (*ASYMMETRIC[:4], .72, .89, 1.12, 1.27, *ASYMMETRIC[8:])
    r = evaluate_design(x, limited)
    assert r["geometry_valid"]
    assert r["measurements"] == evaluate_design(x, original)["measurements"]
    assert r["constraint_margins"]["bottom_0_mean_envelope_lower"] == pytest.approx(-.03)
    assert r["constraint_margins"]["bottom_3_mean_envelope_upper"] == pytest.approx(-.02)
    assert min(v for k, v in r["constraint_margins"].items() if k.startswith("left_") and "envelope" in k) > 0


def test_reproducible_starts_share_exact_coordinates():
    d, uniform, _ = load_source()
    args = row_vector(d, "D"), row_vector(uniform, "uniform")
    starts = list(paired_starts(*args))
    assert starts == list(paired_starts(*args))
    assert [s[0] for s in starts] == ["near_D"] * 24 + ["near_uniform"] * 8 + ["broad"] * 32
    for _, e, f in starts:
        assert (f[0], *f[4:]) == e
    assert any(len(set(f[:4])) == 4 and len(set(f[4:8])) == 4 for _, _, f in starts)
