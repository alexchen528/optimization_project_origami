"""Fixed target registration and physically scaled KKT multipliers."""

import numpy as np
import pytest

from folding_demo.studies.layout_coverage.constraint_sensitivity_study import kkt_fit, load_source, span_search
from folding_demo.evaluate import evaluate_design, parameters_vector


@pytest.mark.parametrize("steps", ((1, 0), (-1, 0), (0, 1), (0, -1)))
def test_span_change_does_not_change_target_size_or_registration(steps):
    winners, _, _ = load_source()
    x = parameters_vector(winners[.38]["parameters"])
    base = span_search()
    moved = span_search(*steps)
    assert moved.config.min_width == pytest.approx(base.config.min_width + steps[0] / 100)
    assert moved.config.min_length == pytest.approx(base.config.min_length + steps[1] / 100)
    assert moved.config.coverage_target == moved.guarded.coverage_target == (4.425, 3.0)
    original = evaluate_design(x, base.config)["measurements"]
    changed = evaluate_design(x, moved.config)["measurements"]
    assert original["coverage_target_bounds"] == changed["coverage_target_bounds"]
    assert original["deployment_samples"] == changed["deployment_samples"]


def test_scaling_recovers_physical_prices_and_stationarity():
    j = np.array([[5., 1., 0., 0.], [2., 4., 0., 0.], [1., 0., 10., 1.], [0., 0., -20., -20.]])
    expected = np.array([.56, 16.6, 27.1, 3.])
    g = j.T @ expected
    result = kkt_fit(g, j, np.array([1.5, 1.5, .873, .524]), np.array([44.25, 30., 38., 80.]), 1086.65)
    np.testing.assert_allclose(result["multipliers"], expected, rtol=1e-12)
    assert result["rank"] == 4
    assert result["all_multipliers_nonnegative"]
    assert result["scaled_stationarity_residual_norm"] < 1e-12


def test_saved_active_corners_are_measured_individually():
    winners, _, _ = load_source()
    cfg = span_search().guarded
    evaluation = evaluate_design(parameters_vector(winners[.38]["parameters"]), cfg)
    active = [k for k, v in evaluation["normalized_constraints"].items()
              if "_corner_" in k and k.endswith("_upper") and abs(v) <= cfg.feasibility_tolerance]
    assert len(active) == 16
    assert evaluation["measurements"]["flat_mesh_features"]["maximum_acute_corner_angle_degrees"] == pytest.approx(80.)
