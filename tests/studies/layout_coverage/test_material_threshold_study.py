"""Keep inverse constraints, physical margins, and seed comparisons explicit."""

import numpy as np
import pytest

from folding_demo.evaluate import evaluate_design
from folding_demo.studies.layout_coverage.material_threshold_study import (inverse_search, load_reference, objective_discrepancy,
                                                    panel_margins, sensitivity)
from folding_demo.evaluate import parameters_vector


def test_inverse_uses_both_compact_limits_and_redundant_material_ceiling():
    scenario = inverse_search(.38)
    assert scenario.objective_metric == "material_area"
    assert scenario.config.max_folded_footprint == 1.2 and scenario.config.min_coverage == .38
    assert scenario.guarded.max_folded_footprint < scenario.config.max_folded_footprint
    assert scenario.guarded.min_coverage > scenario.config.min_coverage
    assert scenario.guarded.max_material_area > 4 * 16
    assert (scenario.config.panel_rows, scenario.config.panel_columns) == (4, 4)


def test_saved_parameters_reproduce_original_material_and_package():
    saved, source = load_reference()
    assert len(saved) == 4 and source["sha256"]
    _, _, w = saved[-1]
    e = evaluate_design(parameters_vector(w["parameters"]), inverse_search(.38).config)
    m = e["measurements"]
    assert m["material_area"] == w["material_area"]
    assert m["folded"]["projected_rectangle_area"] == w["folded_footprint"]
    assert len(panel_margins(e)) == 256


def test_panel_margins_and_solver_regression_sign_are_preserved():
    margins = panel_margins({"constraint_margins": {"panel_0_edge_0_lower": -0.001,
                 "panel_0_corner_0_upper": -np.pi / 180, "material_area": 2.5}})
    assert margins == {"panel_0_edge_0_lower": -.01, "panel_0_corner_0_upper": -1.}
    assert objective_discrepancy(10.87, 10.865) == pytest.approx(.5)
    assert objective_discrepancy(10.864, 10.865) is None


def test_one_sided_sensitivity_is_in_cm2_per_hundredth_percentage_point():
    result = sensitivity([{"winner": {"material_area": a}} for a in (10.85, 10.867, 10.8845)])
    assert result["lower_side_cm2_per_0_01_pp"] == pytest.approx(.34)
    assert result["upper_side_cm2_per_0_01_pp"] == pytest.approx(.35)
