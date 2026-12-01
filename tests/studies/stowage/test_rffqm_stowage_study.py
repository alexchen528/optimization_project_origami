from dataclasses import asdict

import numpy as np
import pytest

from folding_demo.evaluate import build_model, evaluate_design
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs
from folding_demo.studies.rffqm_modes.rffqm_mode_coverage import footprint
from folding_demo.rffqm_stowage_box import FixedBoxConfig, box_bounds, box_dimensions, missed_extrema
from folding_demo.studies.stowage.rffqm_stowage_verify import DENSE, HEIGHT, INITIAL, read_archive


@pytest.fixture(scope="module")
def controls():
    archive, _ = read_archive()
    return {mode:min(records,key=footprint)["design"] for mode,records in archive.items()}


def test_box_unions_positions_over_stops_instead_of_taking_maximum_state_span():
    points = np.array([[[0,0,0],[2,1,0],[1,0,3]], [[1,-2,-4],[3,-1,-2],[2,-2,-1]]])
    low, high = box_bounds(points)
    np.testing.assert_array_equal(high-low,[3,3,7])
    assert np.ptp(points,axis=1).max(axis=0).tolist() == [2,1,3]


def test_saved_t2_requires_the_near_endpoint_sample_to_capture_its_full_height(controls):
    p = controls["T2"]
    model = build_model(p["x"],config_for(p,layout_configs(6,.50)[0]))
    dense = box_dimensions(model,DENSE,details=True)
    initial = box_dimensions(model,INITIAL)
    assert len(dense["states"])==301
    assert dense["footprint"]*100==pytest.approx(141.13279642)
    assert dense["height"]*10==pytest.approx(10.48523115)
    assert dense["height"]>max(s["height"] for s in dense["states"])
    missing = missed_extrema(initial,dense,INITIAL,HEIGHT)
    assert missing["z_min"]["gamma_degrees"] == pytest.approx(179.99)
    assert missing["z_min"]["panels"]==[3,4]
    assert missing["z_min"]["vertex"]==4
    all_angles = tuple(sorted({*INITIAL,*(p["gamma_radians"] for p in missing.values())}))
    assert not missed_extrema(box_dimensions(model,all_angles),dense,all_angles,HEIGHT)


def test_direct_solver_uses_guarded_fixed_height_and_can_lift_it_for_fallback(controls):
    p = controls["A"]
    guarded = config_for(p,layout_configs(6,.50)[1])
    fixed = FixedBoxConfig(**asdict(guarded),fixed_box_gammas=INITIAL,
                           fixed_box_height_limit=HEIGHT*(1-5e-6))
    row = evaluate_design(p["x"],fixed)
    h = row["measurements"]["fixed_box"]["height"]
    assert h==pytest.approx(.6533303722045)
    assert row["constraint_margins"]["fixed_box_height"]==pytest.approx(fixed.fixed_box_height_limit-h)
    assert row["normalized_constraints"]["fixed_box_height"]<0
    fallback = FixedBoxConfig(**asdict(guarded),fixed_box_gammas=INITIAL)
    lifted = evaluate_design(p["x"],fallback)
    assert "fixed_box_height" not in lifted["constraint_margins"]
    assert lifted["measurements"]["fixed_box"]==row["measurements"]["fixed_box"]
    assert lifted["measurements"]["folded"]["projected_rectangle_area"]*100==pytest.approx(75.7174615354)
    assert 100*fallback.max_material_area==pytest.approx(1048.379401448461*(1-5e-6))
    assert fallback.coverage_target==(4.,3.) and fallback.min_coverage>.50


def test_box_configuration_requires_exact_endpoint(controls):
    p = controls["A"]
    cfg = config_for(p,layout_configs(6,.50)[1])
    with pytest.raises(ValueError,match="exactly 180"):
        FixedBoxConfig(**asdict(cfg),fixed_box_gammas=INITIAL[:-1])
