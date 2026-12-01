import numpy as np
import pytest

from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for
from folding_demo.geometry import GeometryError
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs
from folding_demo.studies.stowage.rffqm_stop_control import (
    BRACKET_RESOLUTION, FoldReplay, LOCAL, activation, envelope, height_bracket,
    read_archive, residual_degrees, select_hinges,
)


@pytest.fixture(scope="module")
def t2():
    rows, _ = read_archive()
    point = next(r["design"] for name,mode,r in rows if name=="T2_saved")
    return FoldReplay(point,config_for(point,layout_configs(6,.50)[0]))


def test_signed_factor_inverse_retains_exact_endpoints():
    k = .00011948437305536231
    assert activation(0,k)==np.pi
    assert activation(180,k)==0
    grid = np.arange(4.)
    g = [activation(r,k) for r in grid]
    assert all(a>b for a,b in zip(g,g[1:]))
    assert activation(3,-k)==g[-1]
    np.testing.assert_allclose(residual_degrees(g,k),grid,rtol=0,atol=1e-9)


def test_t2_boundary_and_interior_ties_and_panel_normal_mapping(t2):
    groups, boundary = select_hinges(t2.creases,t2.k,(4,6),t2.high.input_crease)
    ids = lambda key: [t2.creases[i].id for i in groups[key]]
    assert ids("input")==["7-8"]
    assert ids("perimeter")==["21-22","26-27"]
    assert ids("anywhere")==[f"{v}-{v+1}" for v in range(21,27)]
    assert [boundary[i] for i in groups["perimeter"]]==[(21,),(27,)]
    j = groups["perimeter"][0]
    gamma = activation(3,t2.k[j])
    _,_,measured = t2.measure(gamma)
    assert np.rad2deg(gamma)==pytest.approx(179.9996414649651,abs=1e-11)
    assert np.rad2deg(measured[j])==pytest.approx(3.,abs=1e-7)


def test_controlled_envelope_uses_extrema_over_all_sampled_stops(t2):
    groups,_ = select_hinges(t2.creases,t2.k,(4,6),t2.high.input_crease)
    _,_,before = envelope(t2,LOCAL,1.)
    _,_,after = envelope(t2,LOCAL,t2.k[groups["perimeter"][0]])
    assert np.all(np.diff(before,axis=0)>=0)
    assert before[-1,2]*10==pytest.approx(10.48523115,abs=1e-7)
    assert after[-1,2]*10==pytest.approx(.29169249,abs=1e-7)
    np.testing.assert_allclose(after[-1,:2].prod()*100,69.56626565,rtol=0,atol=1e-5)


def test_height_crossing_brackets_prefix_envelope_even_when_single_stop_height_falls():
    class Replay:
        def fold(self,gamma):
            local = np.rad2deg(np.pi-gamma)
            z = -.1*local if local<4.1 else 0.
            return np.array([[0.,0.,0.],[1.,0.,z]])

    bracket = height_bracket(Replay(),LOCAL,1.)
    a,b = bracket["passing"],bracket["failing"]
    assert a["local_degrees"]<=4.<=b["local_degrees"]
    assert b["local_degrees"]-a["local_degrees"]<=BRACKET_RESOLUTION
    assert a["height_cm"]<=4<b["height_cm"]


def test_precision_fallback_checks_the_independently_marched_flat_seed(t2, monkeypatch):
    gamma = float(np.deg2rad(163.5))

    def unresolved(_):
        raise GeometryError("Unresolved float64 geometry")

    monkeypatch.setattr(t2.model,"fold",unresolved)
    np.testing.assert_array_equal(t2.fold(gamma),t2.precise(gamma))
    assert t2.precision_replays[gamma]=="Unresolved float64 geometry"
