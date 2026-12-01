"""Check the local-angle inverse and crease group locations."""

import numpy as np
import pytest

from folding_demo.adapter import MiuraDemo
from folding_demo.studies.stowage.crease_control_study import input_shortfall, measured_input_angle, multiplier_groups, on_boundary
from folding_demo.near_closure_creases import (
    flat_multiplier_graph, interior_creases, measure_rotations, predict_rotations, propagate_multipliers,
)


def test_shortfall_mapping_inverts_multiplier_relation():
    local = np.deg2rad(3)
    multipliers = np.array([.17, -.4, 1.0])
    mapped = input_shortfall(local, multipliers)
    assert np.all(np.diff(mapped) > 0)
    assert mapped[-1] == pytest.approx(local, abs=1e-15)
    assert np.all(input_shortfall(0, multipliers) == 0)
    for s, k in zip(mapped, multipliers):
        _, residual = predict_rotations(np.pi - s, k)
        assert residual == pytest.approx(local, abs=1e-14)


def test_magnitude_groups_tie_signs_and_tolerate_roundoff():
    groups = multiplier_groups(np.array([-.5, .17, -.17 - 2e-14, 1, .5]))
    assert groups == [[1, 2], [0, 4], [3]]


@pytest.mark.parametrize(("columns", "edges"), [(4, {"2-7", "17-22"}), (6, {"2-9", "23-30"})])
def test_independent_panel_normals_invert_a_boundary_ended_hinge(columns, edges):
    layout = (4, columns)
    model = MiuraDemo(a=.54, b=.86, alpha=np.pi / 3, delta=np.deg2rad(13),
                      panel_rows=4, panel_columns=columns)
    creases = interior_creases(model.faces)
    graph, input_id, _ = flat_multiplier_graph(model.flat_vertices, creases, *layout)
    k, _ = propagate_multipliers(graph, input_id)
    slow = multiplier_groups(k)[0]
    accessible = [i for i in slow if any(on_boundary(v, layout) for v in creases[i].vertices)]
    assert {creases[i].id for i in accessible} == edges
    assert len(slow) == 4 and len(accessible) == 2
    gammas = np.deg2rad([170., 177., 179., 180.])
    target = np.deg2rad(3)
    for i in [input_id, *accessible]:
        def residual(gamma):
            return measure_rotations(model.fold(gamma), model.faces, creases)[1][i]

        grid = np.array([residual(g) for g in gammas])
        assert np.all(np.diff(grid) < 0)
        assert measured_input_angle(0., gammas, grid, residual) == np.pi
        solved = measured_input_angle(target, gammas, grid, residual)
        assert solved == pytest.approx(np.pi - input_shortfall(target, k[i]), abs=2e-12)
