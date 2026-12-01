"""Regression coverage for the follow-up's inputs, diagnostic, and width refinement."""

from dataclasses import replace

import numpy as np
from scipy.optimize import OptimizeResult

import folding_demo.optimize as optimization
from folding_demo.evaluate import evaluate_design, parameters_vector
from folding_demo.studies.layout_coverage.layout_sweep import CAP, case_config
from folding_demo.studies.layout_coverage.layout_verification import largest_jump, load_reference, new_search, transfer_candidates


def test_missing_targets_come_from_committed_reference():
    _, cases, missing, reference = load_reference()
    assert len(missing) == 24 and len({key[:3] for key in missing}) == 12
    assert len(reference["sha256"]) == 2
    key = ((4, 6), 50, 0, "uniform")
    starts = transfer_candidates(key, cases)
    assert any(s["source"] == "committed_verified_neighbor" and s["source_width_cm"] == 45
               for s in starts)
    assert any(s["source_activation_half_width"] == 5 for s in starts)


def test_material_diagnostic_changes_objective_and_cap_only(monkeypatch):
    key = ((4, 4), 40, 5, "uniform")
    original, lifted = new_search(key, "original_cap"), new_search(key, "min_material")
    assert original.config.max_material_area == CAP
    assert lifted.config.max_material_area == 80
    assert lifted.config == replace(original.config, max_material_area=80)
    assert lifted.guarded == replace(original.guarded, max_material_area=80)

    x0 = (0.5, 2.0, 0.7)
    x1 = (0.7, 0.7, 0.7)
    cfg = replace(case_config((4, 4), 1, 0, "uniform"), min_length=0.1,
                  max_material_area=80, initial=x0)
    first, second = [evaluate_design(x, cfg)["measurements"] for x in (x0, x1)]
    assert second["material_area"] < first["material_area"]
    assert first["folded"]["projected_rectangle_area"] < second["folded"]["projected_rectangle_area"]

    def fake_minimize(fun, x, **kwargs):
        assert fun(np.array(x1)) < fun(x)
        kwargs["callback"](np.array(x1))
        return OptimizeResult(x=x, success=False, status=8, message="synthetic",
                              nit=1, nfev=2, njev=1, fun=fun(x))

    monkeypatch.setattr(optimization, "minimize", fake_minimize)
    result = optimization.optimize_design(cfg, objective_metric="material_area")
    assert parameters_vector(result["selected_feasible_candidate"]["parameters"]) == x1
    assert result["history"][1]["normalized_objective"] == second["material_area"] / first["material_area"]


def test_jump_requires_two_verified_adjacent_targets():
    def winner(area):
        return {"winner": {"folded_footprint": area}}

    data = {((4, 4), 42.5, 5, "uniform"): winner(1),
            ((4, 4), 42.75, 5, "uniform"): winner(1.1),
            ((4, 4), 43, 5, "uniform"): None,
            ((4, 4), 43.25, 5, "uniform"): winner(4)}
    magnitude, lo, hi = largest_jump(data, "uniform", (42.5, 42.75, 43, 43.25))
    assert 0.099 < magnitude < 0.101
    assert (lo, hi) == (42.5, 42.75)
