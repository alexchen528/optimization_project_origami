"""Exact budgets, guarded scaling, and compact recovery classification."""

from dataclasses import replace

import numpy as np
import pytest

import folding_demo.optimize as optimization
from folding_demo.evaluate import evaluate_design
from folding_demo.studies.layout_coverage.width_material_solver import explore
from folding_demo.studies.layout_coverage.width_material_study import CAPS, load_reference, recovery_bracket, reference_parameters, region, study_search


def test_scaling_input_and_guarded_area():
    rows, _ = load_reference()
    row = rows[44.1875, "uniform"]
    x = reference_parameters(row)
    target = study_search(44.25, 1052, "uniform")
    s = 10 * target.guarded.min_width / float(row["worst_deployed_width_cm"])
    assert region(x) == "compact"
    e = evaluate_design((s * x[0], s * x[1], *x[2:]), target.config)
    assert e["geometry_valid"] and e["numerically_feasible"]
    assert e["measurements"]["material_area"] * 100 == pytest.approx(1051.32, abs=.02)
    assert e["measurements"]["folded"]["projected_rectangle_area"] * 100 == pytest.approx(115.84, abs=.02)
    assert min(sample["projected_width"] for sample in
               e["measurements"]["deployment_samples"]) == pytest.approx(target.guarded.min_width, rel=1e-12)


def test_budget_counts_failed_geometry_and_exact_hits_across_starts(monkeypatch):
    target = study_search(44.25, 1052, "uniform").guarded
    x = (0.5, 1.84, np.deg2rad(45.5))
    target = replace(target, initial=x)

    def fake_minimize(fun, x, **kwargs):
        fun(x)
        fun(x)
        infeasible = x.copy()
        infeasible[0] = -0.2  # Expected geometry failure.
        fun(infeasible)
        fun(infeasible)
        another = x.copy()
        another[1] += 1e-6
        kwargs["callback"](another)
        raise AssertionError("The budget should stop before this point")

    monkeypatch.setattr(optimization, "minimize", fake_minimize)
    shared = {}
    a = optimization.optimize_design(target, evaluation_budget=2, shared_evaluations=shared)
    assert len(shared) == 2 and a["search_evaluation_counts"]["geometry_failures"] == 1
    assert not a["solver"]["success"] and a["solver"]["returned_point"] is None
    first = optimization.EvaluationCache(target, shared, limit=1)
    first(x)
    first((-0.2, *x[1:]))
    assert first.new_evaluations == 0
    first((x[0], x[1] + 1e-6, x[2]))
    assert first.new_evaluations == 1 and len(shared) == 3
    with pytest.raises(optimization.EvaluationLimit):
        first((x[0], x[1] + 2e-6, x[2]))


@pytest.mark.parametrize("method", ["sobol", "differential_evolution"])
def test_exploration_budget_includes_geometry_failures(method):
    sized, counts = explore(study_search(44.25, 1052, "nonuniform"), method, 81201, budget=32)
    assert counts["distinct_geometry_evaluations"] == 32
    assert counts["geometry_failures"] + len(sized) == 32
    assert counts["requests"] - counts["cache_hits"] == 32


def test_recovery_bracket_uses_tested_caps_only():
    def row(cap, compact):
        return {"cap_cm2": cap, "families": {"uniform": {"regions": {"compact": compact}}}}

    assert recovery_bracket([row(CAPS[0], None), row(1050, None)], "uniform") == (1050, None)
    assert recovery_bracket([row(CAPS[0], True), row(1050, True)], "uniform") == (None, CAPS[0])
    assert recovery_bracket([row(1052, True), row(1050, None), row(1051, None)], "uniform") == (1051, 1052)
