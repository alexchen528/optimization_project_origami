"""Check the enclosure constraint, dense replay, and missed-angle refinement."""

from dataclasses import replace

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.studies.stowage.enclosure_redesign_study import (
    DENSE_ANGLES, SOLVE_ANGLES, enclosure_search, refinement_trigger, stowage_check,
)
from folding_demo.evaluate import evaluate_design
from folding_demo.studies.layout_coverage.layout_coverage_study import MIN_AREA, case_search


@pytest.mark.parametrize("family,x,expected_height", [
    ("uniform", (.5000000000005987, 1.0835903654299353, 1.008343155502797), 3.13700636),
    ("nonuniform", (.535761415153961, .8479278663618337, 1.1657214452634947, .230542956331121), 4.97922000),
])
def test_height_is_direct_z_extent_and_only_new_constraint(family, x, expected_height):
    original = case_search((4, 6), family, 1100, MIN_AREA).config
    search = enclosure_search(family)
    baseline = evaluate_design(x, original)
    constrained = evaluate_design(x, search.config)
    assert set(constrained["constraint_margins"]) - set(baseline["constraint_margins"]) == {
        f"stowage_sample_{i}_height" for i in range(4)
    }
    for key in baseline["constraint_margins"]:
        assert constrained["constraint_margins"][key] == baseline["constraint_margins"][key]
    assert baseline["measurements"]["folded"] == constrained["measurements"]["folded"]
    assert search.guarded.max_stowage_height * 10 == pytest.approx(3.99998)
    model = MiuraDemo(*x, panel_rows=4, panel_columns=6)
    for i, g in enumerate(SOLVE_ANGLES):
        height = np.ptp(model.fold(np.deg2rad(g))[:, 2])
        assert constrained["constraint_margins"][f"stowage_sample_{i}_height"] == pytest.approx(.4 - height)
    dense = stowage_check(x)
    assert len(DENSE_ANGLES) == dense["state_count"] == 301
    assert dense["worst_height_state"]["gamma_degrees"] == 177
    assert dense["worst_height_state"]["height_cm"] == pytest.approx(expected_height, abs=1e-8)
    assert dense["passed"] is (expected_height < 4)
    assert dense["signed_height_margin_cm"] == pytest.approx(4 - expected_height, abs=1e-8)


def test_activate_refinement_only_for_missed_stowage_angles():
    search = enclosure_search("uniform")
    x = (.5, 1., 1.)
    with pytest.raises(ValueError, match="Stowage requires"):
        replace(search.config, stowage_gammas=(np.pi, np.pi))
    check = {"stowage": {"passed": False, "worst_height_state": {"gamma_degrees": 177.08}},
             "layout_verification": None, "x": x}
    assert refinement_trigger(check, search) == {"window": "stowage", "gamma_degrees": 177.08, "x": x}
    assert refinement_trigger(check, enclosure_search("uniform", (177., 177.08, 178., 179., 180.))) is None
    check["stowage"]["passed"] = True
    assert refinement_trigger(check, search) is None
