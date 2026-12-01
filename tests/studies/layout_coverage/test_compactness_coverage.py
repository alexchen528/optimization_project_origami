"""Nested two-angle geometry, footprint bounds, and auxiliary coverage variable."""

import numpy as np
import pytest
from scipy.optimize import OptimizeResult

from folding_demo.adapter import MiuraDemo
from folding_demo.checks import validate_demo
from folding_demo.studies.layout_coverage.compactness_coverage_study import rank_candidates, tradeoff_search
from folding_demo.coverage_epigraph import sample_coverages, solve_coverage
from folding_demo.evaluate import evaluate_design, parameters_vector


def test_zero_second_adjustment_matches_geometry_and_metrics():
    x = (.75, 1.35, np.deg2rad(55), np.deg2rad(2))
    one, two = MiuraDemo(*x), MiuraDemo(*x, 0.)
    for gamma in (0., np.deg2rad(85), np.pi / 2, np.deg2rad(95), np.pi):
        np.testing.assert_array_equal(one.fold(gamma), two.fold(gamma))
    a = evaluate_design(x, tradeoff_search(450, "nonuniform").config)
    b = evaluate_design((*x, 0.), tradeoff_search(450, "two_adjustments").config)
    assert a["measurements"] == b["measurements"]
    assert parameters_vector(b["parameters"]) == (*x, 0.)


def test_nonzero_second_adjustment_changes_compatible_geometry():
    x = (.75, 1.35, np.deg2rad(55), 0.)
    one, two = MiuraDemo(*x), MiuraDemo(*x, np.deg2rad(-3))
    assert np.max(abs(one.flat_vertices - two.flat_vertices)) > .01
    validation = validate_demo(two)
    assert validation["angle_count"] == 19 and validation["passed"]
    assert validation["upstream_interior_agreement"]["passed"]
    e = evaluate_design((*x, two.delta2), tradeoff_search(None, "two_adjustments").config)
    assert e["geometry_valid"] and e["measurements"]["analytic_material_area"] is None


def test_cap_inequality_uses_exact_folded_area():
    x = (.5, 1.8468897731358908, np.deg2rad(45.20517534072489))
    original = tradeoff_search(120, "uniform").config
    e = evaluate_design(x, original)
    folded = e["measurements"]["folded"]["projected_rectangle_area"]
    assert e["constraint_margins"]["folded_footprint"] == 1.2 - folded
    assert e["normalized_constraints"]["folded_footprint"] == 1 - folded / 1.2


def test_epigraph_probes_reuse_geometry_and_constrain_all_activations(monkeypatch):
    search = tradeoff_search(120, "uniform")
    x = (.5, 1.8468897731358908, np.deg2rad(45.20517534072489))
    e = evaluate_design(x, search.guarded)

    def fake_minimize(fun, initial, **kwargs):
        assert initial[-1] == min(sample_coverages(e))
        probe = initial.copy()
        probe[-1] += .005
        assert fun(probe) < fun(initial)
        values = kwargs["constraints"]["fun"](probe)
        assert len(values) == 273
        np.testing.assert_allclose(values[-5:], np.array(sample_coverages(e)) - probe[-1])
        assert min(values[-5:]) < 0
        kwargs["callback"](probe)
        return OptimizeResult(x=initial, success=True, status=0, message="test")

    monkeypatch.setattr("folding_demo.coverage_epigraph.minimize", fake_minimize)
    report, _ = solve_coverage(search.guarded, x, {}, 1)
    assert report["geometry_evaluations_new"] == 1
    assert len(report["history"]) == 2 and not report["history"][-1]["numerically_feasible"]


def test_dense_minimum_can_trigger_off_grid_retry():
    class Search:
        config = tradeoff_search(120, "uniform").config

        def verify(self, x):
            return {"passed": True, "check_id": 1,
                    "dense_deployment": {"worst_coverage": {"value": .37, "activation_gamma_radians": 1.59}},
                    "original_evaluation": {"constraint_margins": {"folded_footprint": .1}}}

        def winner(self, check, source, rank):
            return {"folded_footprint": 1.1}

    candidates = [{"x": (.5, 1.85, .8), "search_t": .371, "search_footprint": 1.1, "source": {}}]
    winner, attempts, missed = rank_candidates(Search(), candidates, stop_for_refinement=True)
    assert winner["signed_margin_to_t"] == pytest.approx(-.001)
    assert missed["activation"]["activation_gamma_radians"] == 1.59
    assert attempts[0]["passed"]
