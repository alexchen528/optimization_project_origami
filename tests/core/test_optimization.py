"""Regression, invariance, constrained solve, and honest failure reporting."""

from dataclasses import replace
from itertools import product

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.checks import validate_demo
from folding_demo.config import UniformMiuraConfig
from folding_demo.evaluate import evaluate_design
from folding_demo.geometry import GeometryError, TOLERANCE, check_geometry
from folding_demo.optimize import EvaluationCache, optimize_uniform, save_outputs

CONFIG = UniformMiuraConfig()


def test_original_seed_regression():
    e = evaluate_design(CONFIG.initial)
    assert e["geometry_valid"] and e["numerically_feasible"]
    m = e["measurements"]
    assert m["deployed"]["projected_width"] == pytest.approx(4.4, abs=1e-10)
    assert m["deployed"]["projected_length"] == pytest.approx(3.117691453624, abs=1e-10)
    assert m["material_area"] == pytest.approx(13.856406460551, abs=1e-10)
    assert m["folded"]["projected_rectangle_area"] == pytest.approx(2.598076211353, abs=1e-10)


@pytest.mark.parametrize("a,b,angle", list(product((0.5, 2.0), (0.5, 2.0), (30, 80))) +
                         [(1.2, 0.8, 40), (0.8, 1.7, 50), (1.3, 1.1, 70)])
def test_changed_parameters_are_rigid_across_path(a, b, angle):
    model = MiuraDemo(a, b, np.deg2rad(angle))
    assert validate_demo(model)["passed"]
    assert np.all(model._engine.sigmas[1:4, 1:4] == -1)
    e = evaluate_design((a, b, np.deg2rad(angle)))
    assert e["geometry_valid"]
    assert e["measurements"]["material_area"] == pytest.approx(16 * a * b * np.sin(np.deg2rad(angle)), rel=1e-12)


def test_stable_adapter_retains_upstream_interior_branch():
    # Compare the entire fold (not just one trigonometric identity) away from
    # arccos's ill-conditioned endpoints. Upstream checksums are tested separately.
    from origami.RFFQMOrigami import RFFQM

    model = MiuraDemo(0.7, 1.6, np.deg2rad(73))
    original = RFFQM(model._engine.initial_dots.copy(), sigmas=model._engine.sigmas.copy())
    for gamma in (0.15, 0.7, np.pi / 2, 2.8):
        raw = original.set_gamma(gamma, should_center=False).dots.T
        reference = (raw - model.origin) @ model.basis
        np.testing.assert_allclose(model.fold(gamma), reference, rtol=0, atol=2e-12)


def test_uniform_scaling_of_coordinates_lengths_and_areas():
    a, b, alpha, scale = 0.8, 1.1, np.deg2rad(55), 1.5
    first = MiuraDemo(a, b, alpha)
    scaled = MiuraDemo(scale * a, scale * b, alpha)
    for gamma in (0, np.pi / 2, np.pi):
        np.testing.assert_allclose(scaled.fold(gamma), scale * first.fold(gamma), atol=1e-12)
        check_geometry(scaled.flat_vertices, scaled.fold(gamma), scaled.faces)
    e1 = evaluate_design((a, b, alpha))["measurements"]
    e2 = evaluate_design((scale * a, scale * b, alpha))["measurements"]
    for state in ("deployed", "folded"):
        for key in ("projected_width", "projected_length"):
            assert e2[state][key] == pytest.approx(scale * e1[state][key])
        assert e2[state]["projected_rectangle_area"] == pytest.approx(scale**2 * e1[state]["projected_rectangle_area"])
    assert e2["material_area"] == pytest.approx(scale**2 * e1["material_area"])


@pytest.mark.parametrize("field,name,value", [("min_width", "deployed_width", 5),
                                             ("min_length", "deployed_length", 4),
                                             ("max_material_area", "material_area", 12)])
def test_inequality_signs(field, name, value):
    feasible = evaluate_design(CONFIG.initial)
    assert all(v > 0 for v in feasible["normalized_constraints"].values())
    violated = evaluate_design(CONFIG.initial, replace(CONFIG, **{field: value}))
    assert violated["geometry_valid"] and not violated["numerically_feasible"]
    assert violated["normalized_constraints"][name] < 0
    assert violated["constraint_margins"][name] < 0


def test_bounds_and_acceptance_tolerance_are_independent_of_solver_ftol():
    x = (0.49, 1.6, np.pi / 3)
    e = evaluate_design(x, replace(CONFIG, ftol=0.1))
    assert e["geometry_valid"] and not e["numerically_feasible"]
    assert e["normalized_bound_margins"]["a_lower"] < 0
    m = evaluate_design(CONFIG.initial)["measurements"]
    width = m["deployed"]["projected_width"]
    assert evaluate_design(CONFIG.initial, replace(CONFIG, min_width=width / (1 - 0.5e-6)))["numerically_feasible"]
    assert not evaluate_design(CONFIG.initial, replace(CONFIG, min_width=width / (1 - 2e-6)))["numerically_feasible"]


def test_exact_cache_does_not_erase_finite_differences():
    cache = EvaluationCache(CONFIG)
    first = cache(CONFIG.initial)
    perturbed = np.array(CONFIG.initial)
    perturbed[0] += 1e-12
    assert cache(CONFIG.initial) is first
    assert cache(perturbed) is not first
    assert len(cache.cache) == 2 and len(cache.archive) == 2


@pytest.fixture(scope="module")
def optimized():
    return optimize_uniform()


def test_default_optimization_independently_feasible_and_improved(optimized):
    assert optimized["solver"]["success"]
    assert optimized["selected_independently_accepted"] and optimized["objective_improved"]
    selected = optimized["selected_feasible_candidate"]
    p = selected["parameters"]
    fresh = evaluate_design((p["a"], p["b"], p["alpha_radians"]))
    assert fresh["geometry_valid"] and fresh["numerically_feasible"]
    assert fresh["max_normalized_violation"] <= CONFIG.feasibility_tolerance
    assert fresh["measurements"]["folded"]["projected_rectangle_area"] < optimized["objective_reference_area"] * 0.99
    path = validate_demo(MiuraDemo(p["a"], p["b"], p["alpha_radians"]))
    assert path["passed"]
    assert path["states"][0]["gamma_radians"] == 0
    assert path["states"][-1]["gamma_radians"] == np.pi
    assert path["max_scaled_planarity_error"] <= TOLERANCE
    assert optimized["collision_status"] == "not screened"
    assert optimized["feasible_archive"][0]["parameters"] == optimized["initial_design"]["parameters"]


def test_true_history_and_exported_coordinates(optimized, tmp_path):
    import csv
    import json

    save_outputs(optimized, tmp_path)
    saved = json.loads((tmp_path / "report.json").read_text())
    history = list(csv.DictReader((tmp_path / "history.csv").open()))
    assert len(history) == len(saved["history"])
    assert history[0]["source"] == "initial"
    assert all(row["source"] == "callback" for row in history[1:])
    for name in ("initial", "selected"):
        data = np.load(tmp_path / f"{name}_coordinates.npz")
        assert data["faces"].shape == (16, 4)
        check_geometry(data["flat"], data["folded"], data["faces"])
        assert data["gamma_radians"][-1] == np.pi
    # Reusing an output directory for an infeasible run must remove old selection
    # coordinates while keeping a figure and coordinates for the current seed.
    infeasible = optimize_uniform(replace(CONFIG, min_width=100, min_length=100, maxiter=1))
    save_outputs(infeasible, tmp_path)
    assert not (tmp_path / "selected_coordinates.npz").exists()
    assert (tmp_path / "initial_coordinates.npz").exists()


def test_iteration_limit_reports_failure_even_with_a_feasible_archive():
    report = optimize_uniform(replace(CONFIG, maxiter=1))
    assert not report["solver"]["success"]
    assert "did not converge" in report["assessment"]
    assert report["selected_independently_accepted"]


def test_seed_fallback_and_infeasible_callback_are_reported_honestly(monkeypatch):
    import folding_demo.optimize as module
    from scipy.optimize import OptimizeResult

    def failed_solver(fun, x0, **kwargs):
        x = np.array([0.5, 0.5, np.pi / 3])
        kwargs["callback"](x)
        return OptimizeResult(x=x, success=False, status=9, message="Iteration limit reached",
                              nit=1, nfev=1, njev=0, fun=fun(x))

    monkeypatch.setattr(module, "minimize", failed_solver)
    report = optimize_uniform()
    assert not report["solver"]["success"]
    assert not report["solver"]["returned_point"]["numerically_feasible"]
    assert report["selected_source"] == "initial seed"
    assert not report["objective_improved"]
    assert "did not converge" in report["assessment"]
    assert report["history"][1]["max_normalized_constraint_violation"] > 0
    assert not report["history"][1]["numerically_feasible"]


def test_solver_gets_finite_failure_values_and_stalled_progress_is_flagged(monkeypatch):
    import folding_demo.evaluate as evaluation_module
    import folding_demo.optimize as optimization_module
    from scipy.optimize import OptimizeResult

    def seed_only(a, b, alpha, **layout):
        if (a, b, alpha) != CONFIG.initial:
            raise GeometryError("Synthetic invalid candidate")
        return MiuraDemo(a, b, alpha, **layout)

    def stalled_solver(fun, x0, **kwargs):
        invalid = x0 + [0.01, 0, 0]
        assert np.isfinite(fun(invalid)) and fun(invalid) > fun(x0)
        margins = kwargs["constraints"]["fun"](invalid)
        assert np.all(np.isfinite(margins)) and np.all(margins < 0)
        return OptimizeResult(x=x0, success=True, status=0, message="Synthetic success flag",
                              nit=1, nfev=2, njev=1, fun=fun(x0))

    monkeypatch.setattr(evaluation_module, "MiuraDemo", seed_only)
    monkeypatch.setattr(optimization_module, "minimize", stalled_solver)
    report = optimize_uniform()
    assert report["solver"]["success"]
    assert report["geometry_failures_prevented_progress"]
    assert "No meaningful valid progress" in report["assessment"]
    assert report["selected_source"] == "initial seed"
    assert not report["objective_improved"]


def test_impossible_requirements_never_select_infeasible_point():
    report = optimize_uniform(replace(CONFIG, min_width=100, min_length=100, maxiter=5))
    assert not report["solver"]["success"]
    assert report["selected_feasible_candidate"] is None
    assert not report["selected_independently_accepted"]
    assert not report["solver"]["returned_point"]["numerically_feasible"]


def test_expected_failure_has_reason_and_code_errors_propagate(monkeypatch):
    import folding_demo.evaluate as module

    assert not evaluate_design((-1, 1, np.pi / 3))["geometry_valid"]
    assert "finite" in evaluate_design((np.nan, 1, np.pi / 3))["failure_reason"]

    def failed_fold(self, gamma):
        if gamma == np.pi:
            raise GeometryError("diagnostic endpoint failure")
        return self.flat_vertices.copy()

    monkeypatch.setattr(MiuraDemo, "fold", failed_fold)
    report = optimize_uniform()
    assert not report["solver"]["success"]
    assert "exact gamma=pi endpoint" in report["initial_design"]["failure_reason"]
    assert report["geometry_failures"][0]["reason"].endswith("diagnostic endpoint failure")
    assert report["selected_feasible_candidate"] is None

    def programming_error(*args, **kwargs):
        raise TypeError("unexpected code bug")

    monkeypatch.setattr(module, "MiuraDemo", programming_error)
    with pytest.raises(TypeError, match="unexpected code bug"):
        evaluate_design(CONFIG.initial)
