"""Contact topology and geometric predicates, independent of saved designs."""

import numpy as np
import pytest

from folding_demo.collisions import classify_panel_pair
from folding_demo.geometry import GeometryError

SQUARE = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)


def pair(a, b, gamma=1.0, scale=3.0):
    vertices = np.concatenate((a, b))
    return classify_panel_pair(vertices, np.arange(4), np.arange(4, 8), gamma, scale)


def test_disjoint_panels():
    assert pair(SQUARE, SQUARE + [2, 0, 0])["classification"] == "disjoint"
    assert pair(SQUARE, SQUARE + [0, 0, 1])["classification"] == "disjoint"


def test_clear_noncoplanar_crossing_through_both_interiors():
    b = np.array([[0.5, 0.2, -1], [0.5, 0.8, -1], [0.5, 0.8, 1], [0.5, 0.2, 1]])
    result = pair(SQUARE, b)
    assert result["classification"] == "interior_crossing"
    assert result["intersection_length"] == pytest.approx(0.6)
    assert result["minimum_interior_margin"] > 0.1


@pytest.mark.parametrize("other", [([[2, 0, 0], [2, 1, 0]]),
                                  ([[1, 0, 1], [1, 1, 1]])])
def test_valid_shared_edge_contact_including_noncoplanar_hinge(other):
    vertices = np.concatenate((SQUARE, other))
    result = classify_panel_pair(vertices, [0, 1, 2, 3], [1, 4, 5, 2], 1.0, 3.0)
    assert result["classification"] == "allowed_shared_edge"
    assert result["shared_edge_vertex_ids"] == [[1, 2]]


def test_valid_shared_vertex_contact():
    vertices = np.concatenate((SQUARE, [[2, 1, 1], [2, 2, 1], [1, 2, 0]]))
    result = classify_panel_pair(vertices, [0, 1, 2, 3], [2, 4, 5, 6], 1.0, 3.0)
    assert result["classification"] == "allowed_shared_vertex"
    assert result["shared_vertex_ids"] == [2]


def test_unexpected_point_and_edge_contacts_are_distinct_from_crossing():
    assert pair(SQUARE, SQUARE + [1, 1, 0])["classification"] == "unexpected_point_contact"
    assert pair(SQUARE, SQUARE + [1, 0, 0])["classification"] == "unexpected_edge_contact"
    vertical = np.array([[1, 0, 0], [1, 0, 1], [1, 1, 1], [1, 1, 0]], dtype=float)
    assert pair(SQUARE, vertical)["classification"] == "unexpected_edge_contact"


def test_coplanar_overlap_between_neighbors_is_not_excluded():
    vertices = np.concatenate((SQUARE, [[0.5, 0, 0], [0.5, 1, 0]]))
    a, b = [0, 1, 2, 3], [1, 4, 5, 2]
    before = classify_panel_pair(vertices, a, b, np.pi - 1e-12, 3.0)
    endpoint = classify_panel_pair(vertices, a, b, np.pi, 3.0)
    assert before["classification"] == "coplanar_overlap"
    assert before["overlap_area"] == pytest.approx(0.5)
    assert endpoint["classification"] == "allowed_endpoint_stacking"
    assert endpoint["overlap_area"] == pytest.approx(before["overlap_area"])


def test_unshared_positive_area_overlap_is_also_flagged():
    assert pair(SQUARE, SQUARE + [0.25, 0.25, 0])["classification"] == "coplanar_overlap"


def test_near_coplanarity_and_tiny_overlap_are_inconclusive():
    assert pair(SQUARE, SQUARE + [0, 0, 1e-10])["classification"] == "inconclusive"
    assert pair(SQUARE, SQUARE + [1 - 1e-10, 0, 0])["classification"] == "inconclusive"


def test_invariance_to_winding_translation_rotation_and_scale():
    crossing = np.array([[0.5, 0.2, -1], [0.5, 0.8, -1], [0.5, 0.8, 1], [0.5, 0.2, 1]])
    rotation = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
    for factor in (1e-3, 1, 1e3):
        a = factor * (SQUARE @ rotation.T + [2, -3, 4])
        b = factor * (crossing[::-1] @ rotation.T + [2, -3, 4])
        assert pair(a, b, scale=3 * factor)["classification"] == "interior_crossing"


def test_shared_vertex_does_not_exempt_an_interior_crossing():
    # Both convex panels extend from their common corner along the same plane
    # intersection ray. Their common ID permits only the corner, not that ray.
    a = np.array([[0, 0, 0], [1, -1, 0], [2, 0, 0], [1, 1, 0]], dtype=float)
    vertices = np.concatenate((a, [[1, 0, -1], [2, 0, 0], [1, 0, 1]]))
    result = classify_panel_pair(vertices, [0, 1, 2, 3], [0, 4, 5, 6], 1.0, 4)
    assert result["shared_vertex_ids"] == [0]
    assert result["classification"] == "interior_crossing"


def test_same_361_sample_values_include_exact_required_states():
    from folding_demo.screen_collisions import GAMMAS

    assert len(GAMMAS) == 361
    assert GAMMAS[0] == 0 and GAMMAS[-1] == np.pi and GAMMAS[180] == np.pi / 2
    np.testing.assert_allclose(np.diff(GAMMAS), np.pi / 360, rtol=0, atol=5e-16)


def test_all_120_pairs_and_failed_fold_are_visible():
    from folding_demo.adapter import MiuraDemo
    from folding_demo.screen_collisions import screen_model

    model = MiuraDemo()
    original_fold = model.fold

    def fold(gamma):
        if gamma == np.pi / 2:
            raise GeometryError("Synthetic fold failure")
        return original_fold(gamma)

    model.fold = fold
    result = screen_model(model, angles=[0, np.pi / 2, np.pi])
    assert result["states_requested"] == 3
    assert result["states_pair_checks_complete"] == 2
    assert result["states"][0]["status"] == "conclusive"
    assert result["unordered_panel_pairs_per_state"] == 120
    assert result["total_pair_checks"] == 240
    assert result["has_inconclusive_checks"] and result["status"] == "inconclusive"
    assert result["fold_or_geometry_failures"][0]["reason"] == "Synthetic fold failure"


def synthetic_model(second):
    from types import SimpleNamespace

    v = np.concatenate((SQUARE, second))
    return SimpleNamespace(flat_vertices=v, faces=np.arange(8).reshape(2, 4), fold=lambda gamma: v.copy())


def test_unexpected_events_have_locations_nearby_rechecks_and_a_plot(tmp_path):
    from folding_demo.screen_collisions import save_first_flag, screen_model

    b = np.array([[0.5, 0.2, -1], [0.5, 0.8, -1], [0.5, 0.8, 1], [0.5, 0.2, 1]])
    model = synthetic_model(b)
    result = screen_model(model, angles=[0, np.pi / 2, np.pi])
    assert result["has_confirmed_collision"] and result["status"] == "collision_detected"
    assert result["counts_by_event_type"]["interior_crossing"] == 3
    first = result["first_flagged_event"]
    assert first["gamma_radians"] == 0 and first["panel_ids"] == [0, 1]
    assert first["nearby_rechecks"][0]["classification"] == "interior_crossing"
    save_first_flag(model, result, tmp_path, "synthetic")
    assert (tmp_path / result["first_flag_plot"]).is_file()


def test_ambiguous_checks_and_their_rechecks_are_visible():
    from folding_demo.screen_collisions import screen_model

    result = screen_model(synthetic_model(SQUARE + [0, 0, 1e-10]), angles=[0, np.pi / 2, np.pi])
    assert result["status"] == "inconclusive" and result["has_inconclusive_checks"]
    assert result["states_pair_checks_complete"] == 3
    assert result["states_successfully_checked_conclusively"] == 0
    assert result["counts_by_event_type"]["inconclusive"] == 3
    assert result["nearby_rechecks"]["pair_counts_by_event_type"]["inconclusive"] > 0


def test_collision_found_at_a_nearby_recheck_changes_overall_result():
    from folding_demo.screen_collisions import screen_model

    model = synthetic_model(SQUARE + [0, 0, 1e-10])
    rotation = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])

    def fold(gamma):
        v = model.flat_vertices.copy()
        if gamma != np.pi / 2:
            center = v[4:].mean(axis=0)
            v[4:] = (v[4:] - center) @ rotation.T + center
        return v

    model.fold = fold
    result = screen_model(model, angles=[np.pi / 2])
    assert result["counts_by_event_type"]["inconclusive"] == 1
    assert result["status"] == "collision_detected"
    assert not result["has_confirmed_collision_at_primary_samples"]
    assert result["has_confirmed_collision_at_nearby_rechecks"]


def test_read_only_inputs_and_exact_parameter_sources(monkeypatch, tmp_path):
    import json
    import folding_demo.screen_collisions as module

    uniform = {"a": 1.0, "b": 1.0, "alpha_radians": float(np.pi / 3)}
    nonuniform = {**uniform, "delta_radians": float(np.deg2rad(3))}
    paths = [tmp_path / "uniform.json", tmp_path / "nonuniform.json"]
    paths[0].write_text(json.dumps({"solver": {"returned_point": {"parameters": uniform}},
                                   "selected_feasible_candidate": {"parameters": nonuniform}}))
    paths[1].write_text(json.dumps({"solver": {"returned_point": {"parameters": uniform}},
                                   "selected_feasible_candidate": {"parameters": nonuniform}}))
    originals = [p.read_bytes() for p in paths]
    screen = module.screen_model
    monkeypatch.setattr(module, "screen_model", lambda model, progress=None: screen(model, angles=[0, np.pi / 2, np.pi]))
    report = module.run_screen(*paths, tmp_path / "output")
    assert report["designs"]["uniform"]["source"]["parameters"] == uniform
    assert report["designs"]["nonuniform"]["source"]["parameters"] == nonuniform
    assert all(d["source"]["input_unchanged"] for d in report["designs"].values())
    assert [p.read_bytes() for p in paths] == originals
    source = tmp_path / "source" / "report.json"
    source.parent.mkdir()
    source.write_bytes(originals[0])
    with pytest.raises(ValueError, match="overwrite"):
        module.run_screen(source, paths[1], source.parent)
