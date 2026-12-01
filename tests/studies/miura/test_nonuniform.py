"""Controlled angle perturbation, measured mesh constraints, and fair comparison."""

from dataclasses import replace
import json

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.checks import CHECK_ANGLES, compare_upstream_interior, validate_demo
from folding_demo.config import NonuniformMiuraConfig
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.geometry import (
    GeometryError, TOLERANCE, flat_polygon_areas, material_area, panel_corner_angles,
    panel_distances,
)
from folding_demo.optimize import EvaluationCache, optimize_uniform, save_outputs
from folding_demo.studies.miura.optimize_nonuniform import optimize_nonuniform

CONFIG = NonuniformMiuraConfig()


@pytest.mark.parametrize("x", [(1, 1, np.pi / 3), (0.7, 1.6, np.deg2rad(73))])
def test_zero_perturbation_reproduces_uniform_geometry_and_measurements(x):
    uniform, zero = MiuraDemo(*x), MiuraDemo(*x, delta=0)
    np.testing.assert_array_equal(zero.faces, uniform.faces)
    np.testing.assert_array_equal(zero.flat_vertices, uniform.flat_vertices)
    for gamma in CHECK_ANGLES:
        np.testing.assert_array_equal(zero.fold(gamma), uniform.fold(gamma))
    old = evaluate_design(x)
    new = evaluate_design((*x, 0), CONFIG)
    assert old["geometry_valid"] and new["geometry_valid"]
    assert new["measurements"] == old["measurements"]
    for name, margin in old["normalized_constraints"].items():
        assert new["normalized_constraints"][name] == margin
    # A nonzero build must not contaminate later uniform boundary arrays.
    MiuraDemo(*x, delta=np.deg2rad(2))
    np.testing.assert_array_equal(MiuraDemo(*x).flat_vertices, uniform.flat_vertices)


@pytest.mark.parametrize("delta", [-5, -2, 2, 5])
def test_nonzero_perturbation_folds_and_matches_upstream(delta):
    x = (0.9, 1.4, np.deg2rad(64), np.deg2rad(delta))
    model = MiuraDemo(*x)
    path = validate_demo(model)
    assert path["passed"] and path["angle_count"] == len(CHECK_ANGLES)
    assert path["states"][0]["gamma_radians"] == 0
    assert path["states"][-1]["gamma_radians"] == np.pi
    assert path["upstream_interior_agreement"]["passed"]
    assert compare_upstream_interior(model)["max_scaled_coordinate_error"] <= TOLERANCE
    assert np.all(model._engine.sigmas[1:4, 1:4] == -1)
    assert not np.allclose(model.flat_vertices, MiuraDemo(*x[:3]).flat_vertices)
    e = evaluate_design(x, CONFIG)
    assert e["geometry_valid"]
    assert e["measurements"]["analytic_material_area"] is None
    assert e["residuals"]["relative_material_area_error"] is None
    assert e["residuals"]["relative_polygon_area_error"] <= TOLERANCE
    # Nonuniform material is measured, not the uniform family's analytic proxy.
    proxy = 16 * x[0] * x[1] * np.sin(x[2])
    assert abs(e["measurements"]["material_area"] - proxy) > 1e-3


def test_polygon_area_and_corner_angles_of_a_nonparallelogram():
    vertices = np.array([[0, 0, 0], [2, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    faces = np.array([[0, 1, 2, 3]])
    assert flat_polygon_areas(vertices, faces)[0] == pytest.approx(1.5)
    assert material_area(vertices, faces) == pytest.approx(1.5)
    np.testing.assert_allclose(np.rad2deg(panel_corner_angles(vertices, faces)), [[90, 45, 135, 90]])
    concave = vertices.copy()
    concave[2] = [0.2, 0.2, 0]
    with pytest.raises(GeometryError, match="convex"):
        panel_corner_angles(concave, faces)


def test_interior_edge_limit_can_fail_with_all_design_variables_in_bounds():
    x = (0.5, 1.5, np.pi / 3, np.deg2rad(5))
    e = evaluate_design(x, CONFIG)
    assert e["geometry_valid"] and not e["numerically_feasible"]
    assert min(e["normalized_bound_margins"].values()) >= 0
    model = MiuraDemo(*x)
    # Face 1, edge 1 runs along interior vertex-grid column 2, not a seed boundary.
    assert panel_distances(model.flat_vertices, model.faces)[1, 1] < CONFIG.min_panel_edge
    assert e["normalized_constraints"]["panel_1_edge_1_lower"] < 0
    assert e["constraint_margins"]["panel_1_edge_1_lower"] < 0
    assert len(e["normalized_constraints"]) == 3 + 2 * 64 + 2 * 64


@pytest.mark.parametrize("alpha,delta,side", [(30, -5, "lower"), (80, 5, "upper")])
def test_corner_angle_limits_use_resulting_mesh(alpha, delta, side):
    e = evaluate_design((1, 1, np.deg2rad(alpha), np.deg2rad(delta)), CONFIG)
    assert e["geometry_valid"] and not e["numerically_feasible"]
    assert min(e["normalized_bound_margins"].values()) >= 0
    violations = [v for k, v in e["normalized_constraints"].items()
                  if "_corner_" in k and k.endswith(side)]
    assert min(violations) < -1e-3


def test_each_feature_inequality_has_the_correct_sign():
    x = (1, 1, np.pi / 3, 0)
    for field, value, suffix in (("min_panel_edge", 1.1, "edge_0_lower"),
                                 ("max_panel_edge", 0.9, "edge_0_upper"),
                                 ("min_corner_angle", np.deg2rad(65), "corner_0_lower"),
                                 ("max_corner_angle", np.deg2rad(55), "corner_0_upper")):
        config = replace(CONFIG, **{field: value})
        e = evaluate_design(x, config)
        assert e["geometry_valid"] and not e["numerically_feasible"]
        assert e["normalized_constraints"][f"panel_0_{suffix}"] < 0


def test_cache_preserves_small_delta_perturbations():
    cache = EvaluationCache(CONFIG)
    x = (1, 1, np.pi / 3, 0)
    first = cache(x)
    assert cache(x) is first
    assert cache((1, 1, np.pi / 3, 1e-12)) is not first
    assert len(cache.cache) == 2


@pytest.fixture(scope="module")
def uniform_report(tmp_path_factory):
    path = tmp_path_factory.mktemp("uniform_source") / "report.json"
    path.write_text(json.dumps(optimize_uniform(), allow_nan=False), encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def optimized_nonuniform(uniform_report):
    return optimize_nonuniform(uniform_report=uniform_report)


def test_comparison_uses_fresh_uniform_solver_return(optimized_nonuniform, uniform_report):
    saved = json.loads(uniform_report.read_text())
    p = saved["solver"]["returned_point"]["parameters"]
    expected = parameters_vector(p) + (0.0,)
    r = optimized_nonuniform
    assert tuple(r["configuration"]["initial"]) == expected
    assert tuple(parameters_vector(r["initial_design"]["parameters"])) == expected
    assert r["uniform_baseline"]["path_validation"]["passed"]
    assert r["uniform_baseline"]["evaluation"] == evaluate_design(expected, replace(CONFIG, initial=expected))
    assert r["initial_design"]["measurements"]["material_area"] == pytest.approx(
        saved["solver"]["returned_point"]["measurements"]["material_area"], abs=1e-10)


def test_selected_nonuniform_is_independently_feasible_and_improved(optimized_nonuniform):
    r = optimized_nonuniform
    assert r["solver"]["success"] and r["solver_returned_point_feasible"]
    assert r["selected_independently_accepted"]
    p = parameters_vector(r["selected_feasible_candidate"]["parameters"])
    fresh = evaluate_design(p, CONFIG)
    assert fresh["geometry_valid"] and fresh["numerically_feasible"]
    assert fresh["max_normalized_violation"] <= CONFIG.feasibility_tolerance
    model = MiuraDemo(*p)
    edges = panel_distances(model.flat_vertices, model.faces)[:, :4]
    angles = panel_corner_angles(model.flat_vertices, model.faces)
    acute = np.minimum(angles, np.pi - angles)
    tol = CONFIG.feasibility_tolerance
    assert edges.min() >= CONFIG.min_panel_edge * (1 - tol)
    assert edges.max() <= CONFIG.max_panel_edge * (1 + tol)
    assert acute.min() >= CONFIG.min_corner_angle * (1 - tol)
    assert acute.max() <= CONFIG.max_corner_angle * (1 + tol)
    assert validate_demo(model)["passed"]
    assert r["comparison_with_uniform"]["folded_area_reduction_fraction"] > 0
    assert r["comparison_with_uniform"]["folded_area_difference"] < 0
    assert fresh["measurements"]["material_area"] <= CONFIG.max_material_area * (1 + tol)
    assert r["collision_status"] == "not screened"


def test_nonuniform_artifacts_preserve_history_and_mesh(optimized_nonuniform, tmp_path):
    import csv

    save_outputs(optimized_nonuniform, tmp_path)
    saved = json.loads((tmp_path / "report.json").read_text())
    with (tmp_path / "history.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len(saved["history"])
    assert rows[0]["source"] == "initial" and float(rows[0]["delta_radians"]) == 0
    assert all(row["source"] == "callback" for row in rows[1:])
    for name in ("initial", "selected"):
        with np.load(tmp_path / f"{name}_coordinates.npz") as data:
            assert data["parameters_a_b_alpha_delta"].shape == (4,)
            assert data["faces"].shape == (16, 4)
            assert data["gamma_radians"][-1] == np.pi
            assert material_area(data["flat"], data["faces"]) == pytest.approx(
                flat_polygon_areas(data["flat"], data["faces"]).sum())
    assert (tmp_path / "comparison.png").is_file()


def test_failed_nonuniform_solve_preserves_seed_and_constraint_vector_shape(monkeypatch, uniform_report):
    import folding_demo.evaluate as evaluation_module
    import folding_demo.optimize as optimization_module
    from scipy.optimize import OptimizeResult

    def zero_only(a, b, alpha, delta, **layout):
        if delta != 0:
            raise GeometryError("Synthetic incompatible perturbation")
        return MiuraDemo(a, b, alpha, delta, **layout)

    def failed_solver(fun, x0, **kwargs):
        invalid = x0 + [0, 0, 0, 0.001]
        assert np.isfinite(fun(invalid))
        margins = kwargs["constraints"]["fun"](invalid)
        assert margins.shape == (259,) and np.all(np.isfinite(margins)) and np.all(margins < 0)
        kwargs["callback"](invalid)
        return OptimizeResult(x=invalid, success=False, status=9, message="Synthetic failure",
                              nit=1, nfev=1, njev=0, fun=fun(invalid))

    monkeypatch.setattr(evaluation_module, "MiuraDemo", zero_only)
    monkeypatch.setattr(optimization_module, "minimize", failed_solver)
    r = optimize_nonuniform(uniform_report=uniform_report)
    assert not r["solver"]["success"] and not r["solver_returned_point_feasible"]
    assert r["selected_source"] == "initial seed"
    assert not r["objective_improved"]
    assert r["geometry_failures"][0]["reason"].endswith("Synthetic incompatible perturbation")


def test_missing_or_failed_uniform_baseline_is_not_silently_replaced(tmp_path):
    with pytest.raises(FileNotFoundError):
        optimize_nonuniform(uniform_report=tmp_path / "missing.json")
    path = tmp_path / "failed.json"
    path.write_text(json.dumps({"solver": {"success": False}}))
    with pytest.raises(ValueError, match="successful solver return"):
        optimize_nonuniform(uniform_report=path)
