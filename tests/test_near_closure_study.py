"""Check the flat-pattern prediction against mesh measurements and root bracketing."""

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.near_closure_creases import (
    flat_multiplier_graph, interior_creases, measure_rotations, predict_rotations,
    propagate_multipliers,
)
from folding_demo.near_closure_study import GAMMAS, find_crossings, tied_creases


@pytest.mark.parametrize("delta", [0.0, np.deg2rad(13)])
def test_flat_multipliers_predict_measured_creases_for_both_design_families(delta):
    alpha = np.deg2rad(60)
    model = MiuraDemo(a=.54, b=.86, alpha=alpha, delta=delta, panel_rows=4, panel_columns=6)
    creases = interior_creases(model.faces)
    graph, input_id, sector_error = flat_multiplier_graph(model.flat_vertices, creases, 4, 6)
    k, path_errors = propagate_multipliers(graph, input_id)
    assert len(creases) == 38 and creases[input_id].vertices == (7, 8)
    assert sector_error < 1e-10
    assert max(error[0] for error in path_errors) < 1e-10
    expected_columns = {1, 2, 3, 4, 5} if delta == 0 else {2}
    lag = [c.id for c in creases if c.vertices[1] - c.vertices[0] == 7
           and c.vertices[0] % 7 in expected_columns]
    if delta == 0:
        assert min(abs(k)) == pytest.approx(np.cos(alpha), abs=1e-12)
    for gamma in (0, np.pi / 4, np.pi / 2, np.deg2rad(177), np.pi - 1e-7, np.pi):
        fold, residual = measure_rotations(model.fold(gamma), model.faces, creases)
        expected_fold, expected_residual = predict_rotations(gamma, k)
        np.testing.assert_allclose(residual, expected_residual, atol=1e-12, rtol=0)
        if gamma < np.pi:
            np.testing.assert_allclose(fold, expected_fold, atol=1e-12, rtol=0)
            assert fold[input_id] == pytest.approx(-gamma, abs=1e-12)
        if gamma in (0, np.pi):
            np.testing.assert_allclose(residual, np.pi - gamma, atol=1e-12, rtol=0)
        else:
            assert tied_creases(residual, creases) == lag


def test_grid_and_all_bracketed_crossings():
    assert GAMMAS[0] == 170 and GAMMAS[-1] == 180
    assert max(np.diff(GAMMAS)) <= .05 + 3e-14
    assert len(GAMMAS[GAMMAS >= 179]) > 21

    def sample(gamma):
        return {"gamma_deg": gamma, "height_cm": 4 + (gamma - 1.2) * (gamma - 2) * (gamma - 3.6)}

    roots = find_crossings([sample(g) for g in [0, 1, 1.5, 2, 3, 4]], 4, "height_cm", sample)
    assert [r["state"]["gamma_deg"] for r in roots] == pytest.approx([1.2, 2, 3.6], abs=1e-10)
    assert [r["direction"] for r in roots] == ["increasing", "decreasing", "increasing"]
