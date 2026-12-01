from types import SimpleNamespace

import numpy as np
import pytest

from folding_demo.studies.stowage.rffqm_stop_sensitivity import (
    BRACKET_STEP, EPSILONS, NestedStops, boxes_and_brackets, first_bracket,
    height_limit, mode_values, prepare, saved_inputs,
)


class MockFold:
    faces = np.array([[0,1,2,3]])

    def fold(self,gamma):
        shift = np.rad2deg(np.pi-gamma)
        return np.array([[0.,0.,-shift], [2.,0.,0.], [2.,1.,0.], [0.,1.,shift/2]])


def test_new_stops_share_exact_closure_and_cumulative_box_faces():
    stop = np.pi-np.deg2rad(.1)
    sweep = NestedStops(MockFold(),{"samples":[{"gamma_radians":np.pi},{"gamma_radians":stop}]})
    sweep.add([.15,.2,.3])
    sweep.measure()
    first,later = sweep.box(.15),sweep.box(.3)
    assert sweep.angles[0]==np.pi
    assert sweep.angles[1]==stop
    assert sweep.upper_index(.15)==3 and sweep.upper_index(.3)==5
    assert later["height"]>first["height"]
    assert later["extrema"]["z_min"]["gamma_radians"]==sweep.points[.3]


def test_height_refinement_brackets_sampled_limit_with_nested_stops():
    sweep = NestedStops(MockFold(),{"samples":[{"gamma_radians":np.pi}]})
    sweep.add([.1,.2,.3])
    lo,hi = height_limit(sweep)
    assert hi-lo<=BRACKET_STEP
    assert sweep.box(lo)["height"]<=.4<sweep.box(hi)["height"]
    assert lo<=.4/1.5<=hi


def test_ranking_excludes_smaller_boxes_that_exceed_the_height_cap():
    def shape(areas, heights):
        return SimpleNamespace(errors=np.array([0.,1.]),areas=np.array(areas),
                               spans=np.c_[np.ones((2,2)),heights])

    sweeps = {"low_a":shape([2.,2.],[.3,.5]),"tall_a":shape([3.,3.],[.3,.3]),"t2":shape([1.,2.5],[.3,.3])}
    modes = {"low_a":"A","tall_a":"A","t2":"T2"}
    unconstrained, capped, fits = mode_values(sweeps,modes,[0.,1.])
    assert first_bracket([0.,1.],unconstrained)==(0.,1.)
    assert first_bracket([0.,1.],capped) is None
    assert np.all(fits)


def test_pinned_profiles_reproduce_baselines_and_keep_crossover_outside_height_cap():
    saved,previous,_,source = saved_inputs()
    details,sweeps,modes = prepare(saved,previous)
    results = boxes_and_brackets(details,sweeps,modes)
    assert source["revision"].startswith("e3f78d2")
    assert results["joint_fit_crossover"] is None
    assert details["T2_fallback"]["epsilon_height_bracket"][1]<.006
    assert details["A_saved"]["epsilon_height_bracket"][0]>.1
    lo,hi = results["xy_crossover"]
    assert .01465<lo<hi<.01467
    assert all(any(r["epsilon_degrees"]==0 for r in d["boxes"]) for d in details.values())
    assert details["T2_fallback"]["boxes"][0]["box"]["footprint"]*100==pytest.approx(69.565752158056)
    assert all(e in sweeps["A_saved"].points for e in EPSILONS)
