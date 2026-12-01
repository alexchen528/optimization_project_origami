import numpy as np
import pytest

from folding_demo.studies.rffqm_modes import rffqm_alternate_followup as study
from folding_demo.evaluate import build_model, evaluate_design
from folding_demo.studies.rffqm_modes.rffqm_alternate_inputs import (
    CONTROL_ANGLE, CONTROL_PAIR, pair_control, read_archive, rejection_inventory,
)
from folding_demo.studies.rffqm_modes.rffqm_alternate_repair import choose_targets, repair_config
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs
from folding_demo.rffqm_panel_separation import signed_separation


@pytest.fixture(scope="module")
def transfer():
    return read_archive()


def test_repair_margin_has_the_expected_sign_for_saved_crossing_and_control(transfer):
    controls, rejects, _, _ = transfer
    samples = ((CONTROL_ANGLE,*CONTROL_PAIR),)
    for record, expected, sign in ((controls[0],"disjoint",1),(rejects[0],"interior_crossing",-1)):
        check = pair_control(record)
        assert check["classification"]["classification"] == expected
        assert check["independent"]["classification"] == expected
        assert sign*check["score"] > 0
        point = record["design"]
        original, _ = layout_configs(6)
        cfg = config_for(point,original)
        normal = evaluate_design(point["x"], cfg)
        targeted = evaluate_design(point["x"],repair_config(cfg,samples))
        assert normal["geometry_valid"] and targeted["geometry_valid"]
        assert normal["measurements"] == targeted["measurements"]
        (key,) = targeted["constraint_margins"].keys() - normal["constraint_margins"].keys()
        assert key.startswith("separation_2_20_")
        assert sign*targeted["constraint_margins"][key]>0
        assert sign*targeted["normalized_constraints"][key]>0


def test_target_selection_adds_new_distinct_states_and_excludes_endpoint_and_neighbors(transfer):
    controls, rejects, _, _ = transfer
    p = rejects[0]["design"]
    cfg = config_for(p, layout_configs(6)[0])
    faces = build_model(p["x"],cfg).faces
    old = ((CONTROL_ANGLE,*CONTROL_PAIR),)
    new = CONTROL_ANGLE-.001
    events = [
        {"panel_ids":[0,1],"gamma_radians":new},
        {"panel_ids":[2,20],"gamma_radians":np.pi},
        {"panel_ids":[2,20],"gamma_radians":CONTROL_ANGLE},
        {"panel_ids":[2,20],"gamma_radians":new},
        {"panel_ids":[4,22],"gamma_radians":new},
    ]
    targets = choose_targets(events,old,faces)
    assert targets == ((new,4,22),(new,2,20))
    with pytest.raises(ValueError,match="nonendpoint"):
        repair_config(cfg,((np.pi,*CONTROL_PAIR),))


def test_separation_resolves_coplanar_disjointness_without_reinterpreting_overlap():
    panel = np.array([[0.,0.,0.],[1.,0.,0.],[1.,1.,0.],[0.,1.,0.]])
    assert signed_separation(panel,panel+[1.25,0,0]) == pytest.approx(.25)
    assert signed_separation(panel,panel+[0,0,.125]) == pytest.approx(.125)
    assert signed_separation(panel,panel+[.125,0,0]) == 0


def test_archived_crossing_recurrence_checks_all_t2_rejects(transfer):
    _, rejects, _, _ = transfer
    inventory = rejection_inventory(rejects)
    assert len(inventory["by_candidate"]) == 8
    assert len(inventory["pairs"]) == 36
    repeat = next(r for r in inventory["pairs"] if r["pair"]==CONTROL_PAIR)
    assert repeat["rejects_with_crossing"] == 8
    first_pairs = [tuple(r["first_confirmed"]["panel_ids"]) for r in inventory["by_candidate"]]
    assert first_pairs == [CONTROL_PAIR]*6 + [(4,22)]*2


def test_smaller_crossing_is_repaired_even_when_a_floor_already_has_a_witness(transfer, monkeypatch):
    controls, rejects, _, _ = transfer
    reject = rejects[0]
    candidate = {**reject, "design":{**reject["design"],"folded_footprint":.7063245315192398}}
    passing = controls[1]
    mode = {"id":"T2","seeds":[candidate["design"]]}
    ordinary = {"targets":(),"runs":[],"screens":[],"finalists":[passing,candidate]}
    archived = {"T2":reject,"archived_rejections":rejection_inventory(rejects)}
    repairs = []
    monkeypatch.setattr(study,"solve_rounds",lambda rounds, executor:repairs.extend(rounds))
    monkeypatch.setattr(study,"screen_rounds",lambda *args:None)
    study.repair_wave([mode],.45,[ordinary],archived,2400,study.SEED,
                      None,{"T2":[passing]},{"T2":set()})
    assert len(repairs)==2
    assert all(r["budget"]==1200 and r["centers"][0]["x"]==candidate["design"]["x"] for r in repairs)
    assert set(repairs[0]["targets"]) < set(repairs[1]["targets"])
