from dataclasses import replace
import json

import numpy as np
import pytest

from folding_demo import adapter
from folding_demo.checks import validate_demo
from folding_demo.config import GeneralBoundaryConfig, HISTORICAL_SIGNS
from folding_demo.evaluate import build_model, evaluate_design, model_from_parameters, parameters_vector
from folding_demo.geometry import GeometryError
from folding_demo.studies.rffqm_modes.rffqm_general_boundary import ANGLE_STUDY, BASELINE, general_configs
from folding_demo.studies.rffqm_modes.rffqm_general_pilot import pilot_seeds


def archived_controls():
    study = json.loads(ANGLE_STUDY.read_text())
    g = study["families"][0]
    previous = json.loads(BASELINE.read_text())
    uniform = next(r["winner"]["verification"] for r in previous["results"]
                   if r["family"] == "uniform" and r["name"] == "window_tight")
    recovered = next(c for c in g["checks"] if c["check_id"] == g["independent_recovery"]["check_id"])
    records = {"G": g["winner"]["verification"], "G2": recovered, "uniform": uniform}
    models, x = {}, {}
    for name, c in records.items():
        model = model_from_parameters(c["original_verification"]["original_evaluation"]["parameters"])
        models[name] = model
        x[name] = (*model.left_lengths, *model.bottom_lengths, *map(float, model.boundary_sectors.ravel()))
    return models, x


def test_absolute_boundaries_reproduce_saved_controls_and_input():
    config = replace(general_configs()[0], interior_signs=HISTORICAL_SIGNS)
    old, vectors = archived_controls()
    for name, x in vectors.items():
        model = build_model(x, config)
        for gamma in (0., np.pi/2, np.deg2rad(179.91773), np.pi):
            np.testing.assert_array_equal(model.fold(gamma), old[name].fold(gamma))
        signed = model.check_signed_motion()
        assert signed["input_edge_ids"] == (5, 6)
        assert max(s["max_signed_error_radians"] for s in signed["samples"]) < 1e-10
        e = evaluate_design(x, config)
        assert e["numerically_feasible"]
        assert e["measurements"]["interior_signs"] == HISTORICAL_SIGNS


def test_boundary_signs_are_seeded_only_on_the_L_and_angle_guard_is_checked(monkeypatch):
    config = GeneralBoundaryConfig()
    original = adapter.MarchingAlgorithm
    captured = []

    def record(left, bottom, sigmas):
        captured.append((left.copy(), bottom.copy(), sigmas.copy()))
        return original(left, bottom, sigmas)

    monkeypatch.setattr(adapter, "MarchingAlgorithm", record)
    sector = np.asarray(config.initial[8:]).reshape(9, 2)
    model = adapter.GeneralBoundaryRFFQM(sector, config.initial[:4], config.initial[4:8], config.boundary_signs)
    left, bottom, signs = captured[0]
    np.testing.assert_array_equal(left.T, sector[:5])
    np.testing.assert_array_equal(bottom.T, sector[5:])
    np.testing.assert_array_equal(signs[1:, 1:], np.zeros((4, 4)))
    np.testing.assert_array_equal(signs[tuple(zip(*adapter.BOUNDARY_VERTICES))], config.boundary_signs)
    assert model.interior_signs == HISTORICAL_SIGNS
    sector[4, 0] = adapter.BOUNDARY_ANGLE_GUARD / 2
    with pytest.raises(GeometryError, match="endpoint guard"):
        adapter.march_boundary(sector, config.boundary_signs)


def test_mixed_signed_physics_and_round_trip():
    _, vectors = archived_controls()
    x = pilot_seeds(vectors)[14][1]
    signs = (-1, -1, 1, -1, -1, -1, -1, -1, -1)
    c = replace(general_configs()[0], boundary_signs=signs)
    e = evaluate_design(x, c)
    saved = json.loads(json.dumps(e["parameters"]))
    assert parameters_vector(saved) == x
    mixed = model_from_parameters(saved)
    assert mixed.boundary_signs == signs
    assert mixed.interior_signs == (-1, -1, -1, 1, 1, 1, -1, -1, -1)
    current = mixed.crease_signature(mixed.fold(np.pi/2))
    historical = build_model(vectors["G"], general_configs()[0])
    assert current != historical.crease_signature(historical.fold(np.pi/2))
    check = validate_demo(mixed)
    assert check["angle_count"] == 19
    assert check["upstream_interior_agreement"]["passed"]
    assert check["signed_motion"]["input_edge_ids"] == (5, 6)
    rejected = evaluate_design(x, replace(c, interior_signs=HISTORICAL_SIGNS))
    assert not rejected["geometry_valid"]
    assert "different interior mode" in rejected["failure_reason"]
