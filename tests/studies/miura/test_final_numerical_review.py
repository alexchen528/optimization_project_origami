"""Independent Miura reconstruction and conservative ambiguity escalation."""

import copy
from types import SimpleNamespace

import numpy as np
import pytest

from folding_demo.evaluate import build_model
from folding_demo.geometry import GeometryError
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh, float_vertices
from folding_demo.rffqm_precise_contacts import adjudicate, compare_pair
from folding_demo.rffqm_refined_verification import check_screen, inspect_path
from folding_demo.screen_collisions import RECHECK_OFFSET, screen_model
from folding_demo.studies.consolidation.registry import load_registry, resolve
from folding_demo.studies.miura.final_numerical_review import measure, repair, strict_constraints


@pytest.fixture(scope="module")
def designs():
    return [resolve(e) for e in load_registry()["designs"][:3]]


@pytest.mark.parametrize("index", range(3))
def test_exact_parameter_reconstruction_of_earlier_families(designs, index):
    d = designs[index]
    model = build_model(d["x"], d["original"])
    for digits in PRECISIONS:
        precise = PreciseMesh(d["x"], model, digits, variable_names=d["original"].variable_names)
        assert precise.seed_record["input_vector"] == list(d["x"])
        assert precise.interior_signs == (-1,)*9
        assert precise.flat_agreement_scaled < 1e-12
        for gamma in (0., .7, np.pi/2, np.pi):
            vertices, gap = precise.fold(gamma)
            assert precise.motion_record(gamma, vertices, gap)["passed"]
            np.testing.assert_allclose(float_vertices(vertices), model.fold(gamma), atol=1e-10, rtol=0)


def test_wrong_miura_parameters_are_not_ignored_by_reconstruction(designs):
    d = designs[1]
    model = build_model(d["x"], d["original"])
    wrong = (*d["x"][:-1], d["x"][-1]+1e-5)
    with pytest.raises(GeometryError, match="boundary inputs differ"):
        PreciseMesh(wrong, model, 55, variable_names=d["original"].variable_names)


def ambiguous_screen(model, gamma):
    # A controlled ambiguous primary classification exercises escalation even
    # on platforms whose float64 predicate clears the actual shared crease.
    raw = screen_model(model, angles=(gamma,))
    raw.update(status="inconclusive", has_inconclusive_checks=True,
               states_successfully_checked_conclusively=0)
    raw["flagged_events"] = [dict(gamma_radians=gamma, gamma_degrees=float(np.rad2deg(gamma)),
                                   panel_ids=[8,12], classification="inconclusive",
                                   reason="shared-edge ambiguity regression")]
    return raw


def test_ambiguous_shared_edge_requires_both_precisions_and_nearby_states(designs):
    d = designs[1]
    model = build_model(d["x"], d["original"])
    meshes = [PreciseMesh(d["x"], model, n, variable_names=d["original"].variable_names) for n in PRECISIONS]
    gamma = float(np.deg2rad(179.917735))
    raw = ambiguous_screen(model, gamma)
    before = copy.deepcopy(raw)
    result = check_screen(model, meshes, {}, (gamma,), previous=raw)
    assert result["passed"]
    assert raw == before and result["raw"]["status"] == "inconclusive"
    checks = result["independent"]["events"][0]["independent_checks"]
    assert {c["gamma_radians"] for c in checks} == {gamma, gamma-RECHECK_OFFSET, gamma+RECHECK_OFFSET}
    assert all(c["classification"] == "allowed_shared_edge" for c in checks)
    assert all([p["digits"] for p in c["precision_checks"]] == list(PRECISIONS) for c in checks)
    assert not adjudicate(meshes[:1], raw, {})["passed"]


@pytest.mark.parametrize("kind", ("interior_crossing", "coplanar_overlap", "unexpected_edge_contact", "unexpected_point_contact"))
def test_confirmed_events_cannot_be_cleared_even_by_an_allowed_recheck(designs, monkeypatch, kind):
    d = designs[1]
    model = build_model(d["x"], d["original"])
    raw = ambiguous_screen(model, float(np.deg2rad(179.917735)))
    raw["flagged_events"][0]["classification"] = kind
    monkeypatch.setattr("folding_demo.rffqm_precise_contacts.compare_pair",
                        lambda *args: pytest.fail("A definitive rejection must not be adjudicated away"))
    result = adjudicate([SimpleNamespace(digits=n) for n in PRECISIONS], raw, {})
    assert not result["passed"]
    assert result["status"] == ("collision_detected" if kind in ("interior_crossing","coplanar_overlap")
                                 else "unexpected_contact_detected")


def test_nearby_or_precision_disagreement_stays_unresolved(designs, monkeypatch):
    d = designs[1]
    gamma = float(np.deg2rad(179.917735))
    raw = ambiguous_screen(build_model(d["x"], d["original"]), gamma)
    monkeypatch.setattr("folding_demo.rffqm_precise_contacts.compare_pair",
                        lambda meshes, g, *args: dict(gamma_radians=g, classification=
                                                       "allowed_shared_edge" if g == gamma else "inconclusive"))
    result = adjudicate([SimpleNamespace(digits=n) for n in PRECISIONS], raw, {})
    assert not result["passed"] and result["status"] == "inconclusive"


def test_agreeing_precisions_do_not_hide_an_incomplete_pair_screen(designs):
    d = designs[1]
    model = build_model(d["x"], d["original"])
    meshes = [PreciseMesh(d["x"], model, n, variable_names=d["original"].variable_names) for n in PRECISIONS]
    gamma = float(np.deg2rad(179.917735))
    raw = ambiguous_screen(model, gamma)
    raw["total_pair_checks"] -= 1
    assert not check_screen(model, meshes, {}, (gamma,), previous=raw)["passed"]


def test_ablation_freezes_the_base_triple_and_measures_the_infeasible_counterfactual(designs):
    d=designs[1]
    zero=measure(("counterfactual",(*d["x"][:-1],0.),d["original"]))
    winner=measure(("winner",d["x"],d["original"]))
    assert zero["x"][:3] == winner["x"][:3] == list(d["x"][:3])
    assert zero["row"]["y_margin_cm"] < 0 < winner["row"]["y_margin_cm"]
    assert not zero["row"]["raw_physical_margins_nonnegative"]
    assert zero["row"]["folded_area_cm2"] == pytest.approx(winner["row"]["folded_area_cm2"],abs=1e-10)
    assert not zero["row"]["collision_verified"]


def test_strict_repair_is_separate_from_tolerance_based_acceptance(designs):
    d=designs[1]
    r=repair(d["x"],d["original"])
    assert r["original_evaluation"]["numerically_feasible"]
    assert not strict_constraints(r["original_evaluation"])
    assert r["selected_x"][:3] == list(d["x"][:3])
    measured=measure(("repair",r["selected_x"],d["original"]))
    assert measured["row"]["raw_physical_margins_nonnegative"]
    assert np.rad2deg(d["x"][-1]-r["selected_x"][-1]) == pytest.approx(.0001,abs=1e-12)
