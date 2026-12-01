import json

import mpmath as mp
import numpy as np
import pytest

from folding_demo.evaluate import model_from_parameters
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import SOURCE, replay_points, select_modes
from folding_demo.rffqm_precise_contacts import compare_pair, precise_pair
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh, float_vertices
from folding_demo.rffqm_refined_verification import inspect_path


@pytest.fixture(scope="module")
def source():
    return json.loads(SOURCE.read_text())


def old_check(source, mode, check_id):
    return next(c for s in source["searches"] if s["family"] == mode for c in s["checks"] if c["check_id"] == check_id)


def model(record):
    return model_from_parameters(record["original_verification"]["original_evaluation"]["parameters"])


def test_precision_reconstruction_preserves_rigidity_input_and_anchor(source):
    historical = source["searches"][0]
    c = old_check(source, "A", historical["winner"]["check_id"])
    double = model(c)
    mesh = PreciseMesh(c["x"], double, PRECISIONS[0])
    for gamma in (0., np.pi/4, np.pi/2, np.pi):
        v, error = mesh.fold(gamma)
        record = mesh.motion_record(gamma, v, error)
        assert record["passed"]
        assert record["input_error_radians"] < 1e-40
        np.testing.assert_allclose(float_vertices(v), double.fold(gamma), atol=1e-10, rtol=0)


def test_precise_arccos_isolates_disagreement_on_real_mixed_mode(source):
    c = old_check(source, "B2", 2)
    double = model(c)
    meshes = [PreciseMesh(c["x"], double, d) for d in PRECISIONS]
    r = inspect_path(double, meshes, {}, double.crease_signature(double.fold(np.pi/2)))
    flagged = next(row for row in r["states"] if row["gamma_radians"] == .15)
    assert flagged["upstream_vs_stable_scaled"] > 1e-10
    assert flagged["precise_arccos_vs_stable_scaled"] < 1e-10
    assert r["original_arccos_limit_exceeded"] and r["passed"]


@pytest.mark.parametrize(("mode", "check_id", "gamma", "pair", "kind"), [
    ("A", 4, np.deg2rad(179.796), (9, 13), "allowed_shared_edge"),
    ("B7", 1, np.deg2rad(38.5), (8, 10), "interior_crossing"),
])
def test_real_panel_contacts_agree_across_precisions(source, mode, check_id, gamma, pair, kind):
    c = old_check(source, mode, check_id)
    double = model(c)
    meshes = [PreciseMesh(c["x"], double, d) for d in PRECISIONS]
    assert compare_pair(meshes, gamma, *pair, {})["classification"] == kind


def test_precise_contact_distinguishes_positive_gap_from_endpoint_stacking():
    with mp.workdps(55):
        eps = mp.mpf("1e-40")
        p = [mp.matrix([x, y, 0]) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))]
        delta = mp.matrix([0, 0, mp.mpf("1e-25")])
        args = ((0, 1, 2, 3), (4, 5, 6, 7))
        assert precise_pair(p+[v+delta for v in p], *args, np.pi-.01, 2, eps)["classification"] == "disjoint"
        assert precise_pair(p+p, *args, np.pi-.01, 2, eps)["classification"] == "coplanar_overlap"
        assert precise_pair(p+p, *args, np.pi, 2, eps)["classification"] == "allowed_endpoint_stacking"


def test_pilot_selection_includes_eight_previously_unoptimized_physical_modes(source):
    replay = {k: {"design": p} for k, p, _ in replay_points(source)}
    modes = select_modes(source, replay)
    assert [name for name, _ in modes[:2]] == ["B1", "B2"]
    signs = {tuple(points[0]["rotation_signs"]) for _, points in modes}
    assert len(modes) == len(signs)
    prior = {tuple(r["original_config"]["rotation_signs"]) for r in source["searches"]}
    assert len(signs-prior) == 8
