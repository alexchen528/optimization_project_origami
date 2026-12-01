"""Exact polygon coverage, fixed target placement, and dense retry selection."""

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.studies.layout_coverage.deployed_coverage_study import coverage_search, missed_activation
from folding_demo.evaluate import evaluate_design
from folding_demo.studies.layout_coverage.layout_sweep import CAP
from folding_demo.projected_coverage import coverage_geometry, target_bounds


def projected_panels(panels):
    xy = np.asarray(panels, dtype=float).reshape(-1, 2)
    return np.c_[xy, np.zeros(len(xy))], np.arange(len(xy)).reshape(-1, 4)


def test_overlapping_projections_count_once_and_are_clipped():
    vertices, faces = projected_panels([[(0, 0), (2, 0), (2, 2), (0, 2)],
                                        [(1, 0), (3, 0), (3, 2), (1, 2)]])
    bounds = np.array([[.5, .5], [3.5, 2.5]])
    assert coverage_geometry(vertices, faces, bounds) == pytest.approx(3.75 / 6)
    assert coverage_geometry(vertices, faces[[0, 0]], bounds) == pytest.approx(2.25 / 6)


def test_crossing_edges_and_overlay_partition():
    vertices, faces = projected_panels([[(0, 0), (2, 2), (2, 3), (0, 1)],
                                        [(0, 2), (2, 0), (2, 1), (0, 3)]])
    bounds = np.array([[0, 0], [2, 3]])
    coverage, sections = coverage_geometry(vertices, faces, bounds, pieces=True)
    area = sum(abs(np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(p[:, 1], np.roll(p[:, 0], -1))) / 2
               for p in sections)
    assert coverage == pytest.approx(3.5 / 6)
    assert area == pytest.approx(3.5)


def test_fixed_nominal_target_and_five_inequalities():
    x = (.5, 1.84689, np.deg2rad(45.205175))
    config = coverage_search(CAP * 100, "uniform", .365).guarded
    e = evaluate_design(x, config)
    model = MiuraDemo(*x)
    bounds = target_bounds(model.fold(np.pi / 2), config.coverage_target)
    np.testing.assert_array_equal(bounds, e["measurements"]["coverage_target_bounds"])
    assert len(e["normalized_constraints"]) == 272
    for i, sample in enumerate(e["measurements"]["deployment_samples"]):
        v = model.fold(config.deployment_gammas[i])
        coverage = coverage_geometry(v, model.faces, bounds)
        assert sample["coverage"] == coverage
        assert e["constraint_margins"][f"activation_sample_{i}_coverage"] == coverage - config.min_coverage
    assert not np.array_equal(target_bounds(model.fold(config.deployment_gammas[-1]),
                                            config.coverage_target), bounds)


def test_only_missed_off_grid_violation_requests_retry():
    angles = (1.5, 1.6)
    def check(gamma, margin):
        return {"dense_deployment": {"worst_coverage": {"activation_gamma_radians": gamma, "signed_margin": margin}}}
    cases = [check(1.5, -.02), check(1.51, -.01), check(1.55, -.015), check(1.59, .01)]
    assert missed_activation(cases, angles)["activation_gamma_radians"] == 1.55
    assert missed_activation(cases[:1], angles) is None
