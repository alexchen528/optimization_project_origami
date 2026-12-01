"""Rectangular coverage targets, shared budgets, and two-objective recovery."""

import pytest

from folding_demo.evaluate import evaluate_design
from folding_demo.studies.layout_coverage.layout_coverage_study import (MAX_COVERAGE, MIN_AREA, PILOTS, case_search,
                                                ranked_samples, recovery_bracket)


def test_rectangular_pilot_uses_original_target_and_five_coverage_constraints():
    layout = (4, 6)
    x, (expected_area, expected_percent) = PILOTS[layout]
    scenario = case_search(layout, "nonuniform", 1100, MIN_AREA)
    e = evaluate_design(x, scenario.config)
    assert e["geometry_valid"] and e["numerically_feasible"]
    assert len(e["normalized_constraints"]) == 400
    assert e["measurements"]["folded"]["projected_rectangle_area"] * 100 == pytest.approx(expected_area, abs=.005)
    assert min(s["coverage"] for s in e["measurements"]["deployment_samples"]) * 100 == pytest.approx(expected_percent, abs=.005)
    bounds = e["measurements"]["coverage_target_bounds"]
    assert [b - a for a, b in zip(*bounds)] == pytest.approx([4.425, 3.0])
    assert scenario.guarded.min_coverage > scenario.config.min_coverage
    assert scenario.guarded.max_material_area < scenario.config.max_material_area


def test_package_mode_has_guarded_footprint_and_free_auxiliary_coverage():
    scenario = case_search((6, 4), "uniform", 1085, MAX_COVERAGE)
    assert scenario.config.max_folded_footprint == 1.2
    assert scenario.guarded.max_folded_footprint < 1.2
    assert scenario.config.min_coverage is None and scenario.guarded.min_coverage is None
    samples = [{"base_violation": 0., "material_area": 10.7, "search_t": .381, "search_footprint": 1.25}]
    assert not ranked_samples(samples, scenario.guarded, MAX_COVERAGE)[0]["numerically_feasible"]
    area_scenario = case_search((6, 4), "uniform", 1085, MIN_AREA)
    assert ranked_samples(samples, area_scenario.guarded, MIN_AREA)[0]["numerically_feasible"]


def test_cap_recovery_accepts_witnesses_from_either_objective():
    def cell(cap, task, area, coverage):
        return {"cap_cm2": cap, "task": task, "family": "uniform",
                "winner": {"folded_footprint": area, "worst_coverage": {"value": coverage}}}
    c = [cell(1075, MIN_AREA, 1.3, .381), cell(1075, MAX_COVERAGE, 1.19, .379),
         cell(1085, MIN_AREA, 1.2, .38), cell(1085, MAX_COVERAGE, 1.19, .382)]
    assert recovery_bracket(c[:2], "uniform") == (1075, None, None)
    assert recovery_bracket(c, "uniform") == (1075, 1085, c[-1])
