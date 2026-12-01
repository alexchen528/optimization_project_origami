"""Rectangular geometry, scale separation, and nested Sobol search checks."""

from dataclasses import replace
from math import comb

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.studies.miura.benchmark import collision_screen_passed
from folding_demo.checks import compare_upstream_interior
from folding_demo.evaluate import evaluate_design
from folding_demo.layout_search import promising_starts, reference_shapes, size_shape, sobol_shapes
from folding_demo.studies.layout_coverage.layout_sweep import case_config
from folding_demo.screen_collisions import GAMMAS, screen_model


@pytest.mark.parametrize("rows,columns", [(4, 4), (4, 6), (6, 4), (6, 6)])
def test_rectangular_connectivity_zero_delta_and_uniform_area(rows, columns):
    x = (0.68, 1.05, np.deg2rad(55))
    layout = {"panel_rows": rows, "panel_columns": columns}
    uniform, zero = MiuraDemo(*x, **layout), MiuraDemo(*x, 0.0, **layout)
    vertex_count = (rows + 1) * (columns + 1)
    assert uniform.flat_vertices.shape == (vertex_count, 3)
    assert uniform.faces.shape == (rows * columns, 4)
    assert uniform._engine.sigmas.shape == (rows + 2, columns + 2)
    np.testing.assert_array_equal(uniform.faces[-1], [vertex_count - columns - 3,
                                vertex_count - columns - 2, vertex_count - 1, vertex_count - 2])
    for gamma in (0, np.deg2rad(85), np.pi / 2, np.deg2rad(95), np.pi):
        np.testing.assert_array_equal(zero.fold(gamma), uniform.fold(gamma))
        np.testing.assert_allclose(uniform.fold(gamma)[uniform.faces[-1]],
                                   uniform.flat_vertices[uniform.faces[-1]], rtol=0, atol=1e-12)
    uc = case_config((rows, columns), 40, 5, "uniform")
    nc = case_config((rows, columns), 40, 5, "nonuniform")
    eu, en = evaluate_design(x, uc), evaluate_design((*x, 0), nc)
    assert eu["measurements"] == en["measurements"]
    assert eu["measurements"]["analytic_material_area"] == pytest.approx(rows * columns * x[0] * x[1] * np.sin(x[2]))
    assert len(eu["normalized_constraints"]) == len(en["normalized_constraints"]) == 11 + 16 * rows * columns


@pytest.mark.parametrize("layout", [(4, 6), (6, 4)])
def test_rectangular_scaling_and_perturbed_upstream_agreement(layout):
    cfg = case_config(layout, 42.5, 5, "nonuniform")
    x = (0.8, 1.1, np.deg2rad(61), np.deg2rad(4))
    s = 1.33
    first = evaluate_design(x, cfg)["measurements"]
    scaled = evaluate_design((s * x[0], s * x[1], *x[2:]), cfg)["measurements"]
    for name in ("material_area", "polygon_material_area"):
        assert scaled[name] == pytest.approx(first[name] * s**2, rel=1e-12)
    assert scaled["folded"]["projected_rectangle_area"] == pytest.approx(first["folded"]["projected_rectangle_area"] * s**2, rel=1e-12)
    for a, b in zip(first["deployment_samples"], scaled["deployment_samples"]):
        for dimension in ("projected_width", "projected_length"):
            assert b[dimension] == pytest.approx(s * a[dimension], rel=1e-12)
    a, b = (m["flat_mesh_features"] for m in (first, scaled))
    np.testing.assert_allclose(b["edge_lengths"], s * np.asarray(a["edge_lengths"]), rtol=1e-12)
    np.testing.assert_allclose(b["acute_corner_angles_radians"], a["acute_corner_angles_radians"], rtol=1e-12)
    assert compare_upstream_interior(MiuraDemo(*x, panel_rows=layout[0], panel_columns=layout[1]))["passed"]


def test_sobol_prefix_and_measured_margins_at_computed_scale():
    cfg = case_config((4, 6), 45, 5, "nonuniform", guarded=True)
    extended = list(sobol_shapes(cfg, 2048, 17))
    assert extended[:512] == list(sobol_shapes(cfg, 512, 17))
    assert extended[:1024] == list(sobol_shapes(cfg, 1024, 17))
    assert all(0.25 <= a / b <= 4 and a * b == pytest.approx(1) for a, b, *_ in extended)
    shapes, failed = reference_shapes(replace(cfg, enforce_panel_limits=False), 16, 17)
    assert len(shapes) + len(failed) == 16 and shapes
    for shape in shapes:
        sized = size_shape(shape, cfg, 5)
        measured = evaluate_design(sized["x"], cfg)
        assert measured["geometry_valid"]
        assert measured["measurements"]["folded"]["projected_rectangle_area"] == pytest.approx(sized["scaled_area"], rel=1e-12)
        assert measured["max_normalized_violation"] == pytest.approx(sized["max_normalized_violation"], abs=1e-12)
        if sized["required_scale"] <= sized["maximum_scale"]:
            assert min(sized["normalized_margins"][k] for k in ("width", "length", "edge_lower", "material", "edge_upper")) >= -1e-12


def test_rectangular_pair_counts_and_acceptance():
    model = MiuraDemo(0.68, 1.05, np.deg2rad(55), panel_rows=4, panel_columns=6)
    screen = screen_model(model, angles=(0, np.pi / 2, np.pi))
    pairs = comb(24, 2)
    assert screen["unordered_panel_pairs_per_state"] == pairs
    assert screen["total_pair_checks"] == 3 * pairs
    assert screen["status"] == "no_flagged_events_at_sampled_states"
    complete = {**screen, "states_requested": len(GAMMAS), "states_pair_checks_complete": len(GAMMAS),
                "states_successfully_checked_conclusively": len(GAMMAS), "total_pair_checks": len(GAMMAS) * pairs}
    assert collision_screen_passed(complete, 24)
    assert not collision_screen_passed(complete, 16)


def test_start_ranking_covers_narrow_ratio_region():
    cfg = case_config((4, 4), 40, 5, "uniform", guarded=True)
    shapes, _ = reference_shapes(replace(cfg, enforce_panel_limits=False), 512, 20261127)
    sized = [size_shape(shape, cfg, 5) for shape in shapes]
    starts = promising_starts(sized, 8, cfg.bounds)
    assert len({start["x"] for start in starts}) == 8
    assert any(start["x"][0] / start["x"][1] < 0.5
               and start["max_normalized_violation"] < 0.01 for start in starts)
    assert any(start["x"][0] / start["x"][1] > 2
               and start["numerically_feasible"] for start in starts)
