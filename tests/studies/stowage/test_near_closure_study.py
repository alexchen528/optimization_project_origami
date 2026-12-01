"""Check the flat-pattern prediction against mesh measurements and root bracketing."""

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.near_closure_creases import (
    flat_multiplier_graph, interior_creases, measure_rotations, predict_rotations,
    propagate_multipliers,
)
from folding_demo.studies.stowage.near_closure_study import GAMMAS, find_crossings, fit_last_degree, tied_creases
from folding_demo.studies.stowage import near_closure_transfer_study as transfer


@pytest.mark.parametrize("columns", [4, 6])
@pytest.mark.parametrize("delta", [0.0, np.deg2rad(13)])
def test_flat_multipliers_predict_measured_creases_for_both_design_families(columns, delta):
    alpha = np.deg2rad(60)
    model = MiuraDemo(a=.54, b=.86, alpha=alpha, delta=delta, panel_rows=4, panel_columns=columns)
    creases = interior_creases(model.faces)
    graph, input_id, sector_error = flat_multiplier_graph(model.flat_vertices, creases, 4, columns)
    k, path_errors = propagate_multipliers(graph, input_id)
    stride = columns + 1
    assert len(creases) == 3 * columns + 4 * (columns - 1)
    assert creases[input_id].vertices == (stride, stride + 1)
    assert sector_error < 1e-10
    assert max(error[0] for error in path_errors) < 1e-10
    expected_columns = set(range(1, columns)) if delta == 0 else {2}
    lag = [c.id for c in creases if c.vertices[1] - c.vertices[0] == stride
           and c.vertices[0] % stride in expected_columns]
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


def test_last_degree_fit_ignores_held_out_and_endpoint_rows():
    rows = [{"gamma_deg": g, "height_cm": 100 if g < 179 or g == 180 else 2 * (180 - g)}
            for g in (177, 178, 179, 179.5, 180)]
    assert fit_last_degree(rows, "height_cm", 1, 0.) == (2.0, 0.0, 2)


def test_transfer_predictions_only_fold_last_degree(monkeypatch):
    folded_angles = []

    class TrackedDemo(MiuraDemo):
        def fold(self, gamma):
            folded_angles.append(gamma)
            return super().fold(gamma)

    monkeypatch.setattr(transfer, "MiuraDemo", TrackedDemo)
    rows = transfer.predict_design("uniform", {"a": .54, "b": .86, "alpha_radians": np.pi / 3})
    np.testing.assert_array_equal(folded_angles, np.r_[np.deg2rad(transfer.FIT_GAMMAS), np.pi])
    assert [r["gamma_deg"] for r in rows] == [178., 177.]
    assert all(r["input_crease_id"] == "5-6" and r["training_count"] == 109 for r in rows)
    assert rows[1]["predicted_height_cm"] == pytest.approx(1.5 * rows[0]["predicted_height_cm"])
