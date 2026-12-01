from dataclasses import replace
import json

import numpy as np
import pytest

from folding_demo.studies.miura import benchmark, final_baseline_audit
from folding_demo.adapter import miura_boundaries
from folding_demo.evaluate import build_model, model_from_parameters, parameters_dict, parameters_vector
from folding_demo.studies.rffqm_modes.rffqm_boundary_angles import (ASYMMETRIC_F, family_configs, lift_f, lift_g,
                                                nesting_checks, prepare_starts)
from folding_demo.studies.rffqm_modes.rffqm_design_space import rebuild_check


def test_legacy_split_lifts_exactly_to_both_sector_families():
    records = nesting_checks({})
    assert len(records) == 2
    assert all(row["max_vertex_errors_model_units"] == [0.] * 4 for row in records)
    g = records[0]["vectors"]["G"]
    assert g[9:11] == g[13:15] == (0., 0.)
    assert g[11:13] == (.1 + .04, .1 - .04)


def test_asymmetric_pairs_map_by_physical_vertex_and_preserve_corners():
    base = miura_boundaries(.9, 1.1, 1., 0., 0., 0., 0., 4, 4)
    bottom = np.array([[.007, -.013], [.014, .006], [-.009, .02]])
    left = np.array([[-.003, .011], [.004, -.008], [.02, -.018]])
    result = miura_boundaries(.9, 1.1, 1., 0., 0., 0., 0., 4, 4, bottom_offsets=bottom, left_offsets=left)
    for c in range(1, 4):
        np.testing.assert_array_equal(result[3][:, c-1], base[3][:, c-1] + bottom[c-1])
    for r in range(1, 4):
        np.testing.assert_array_equal(result[2][:, r], base[2][:, r] + left[r-1])
    np.testing.assert_array_equal(result[2][:, [0, 4]], base[2][:, [0, 4]])
    np.testing.assert_array_equal(result[3][:, 3], base[3][:, 3])


def test_saved_all_lengths_and_offsets_reach_independent_verifier(monkeypatch):
    c = replace(family_configs("H")[0], min_width=1., min_length=1., max_material_area=16.)
    x = (*ASYMMETRIC_F[:9], .0007, -.0013, .14, .06, -.0009, .002,
         -.0003, .0011, .0004, -.0008, .002, -.0018)
    saved = json.loads(json.dumps(parameters_dict(x, c.variable_names)))
    assert parameters_vector(saved) == x
    reference = build_model(x, c)
    np.testing.assert_array_equal(model_from_parameters(saved).flat_vertices, reference.flat_vertices)
    seen = []

    def track(screen):
        def wrapped(model, *args, **kwargs):
            assert model.left_lengths == x[:4]
            assert model.bottom_lengths == x[4:8]
            np.testing.assert_array_equal(model.flat_vertices, reference.flat_vertices)
            result = screen(model, *args, **kwargs)
            seen.append(result["states_requested"])
            return result
        return wrapped

    monkeypatch.setattr(benchmark, "screen_model", track(benchmark.screen_model))
    monkeypatch.setattr(final_baseline_audit, "screen_model", track(final_baseline_audit.screen_model))
    checks = rebuild_check(parameters_vector(saved), c)["original_verification"]
    assert checks["original_evaluation"]["parameters"] == saved
    assert checks["dense_deployment"]["samples_successfully_checked"] == 401
    path = checks["finalist_verification"]["path_validation"]
    assert path["angle_count"] == 19 and path["upstream_interior_agreement"]["passed"]
    assert seen == [361, 522]


def test_prepare_starts_records_pilot_and_keeps_shared_coordinates_exact():
    centers = {"F": np.array(lift_g(lift_f(ASYMMETRIC_F))),
               "E": np.array(lift_g(lift_f(ASYMMETRIC_F)))}
    config = {f: family_configs(f)[1] for f in ("G", "H")}
    starts, pilot, runs = prepare_starts(centers, config)
    assert len(pilot["points"]) == 16
    assert len(runs) == len(starts["G"]) == len(starts["H"]) == 64
    for g, h, row in zip(starts["G"], starts["H"], runs, strict=True):
        assert g == h[:15]
        assert all(check["geometry_valid"] for check in row["attempts"][-1]["compatibility"].values())
    assert any(len(row["attempts"]) > 1 for row in runs)
    for c in config.values():
        assert all(b == pytest.approx((-np.pi/12, np.pi/12)) for b in c.bounds[9:])
