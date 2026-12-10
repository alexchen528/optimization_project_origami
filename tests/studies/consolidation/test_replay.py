"""Regressions for archive selection, reused roles and capped acceptance."""

import copy

import numpy as np
import pytest

from folding_demo.studies.consolidation.registry import load_registry, record, resolve, select
from folding_demo.studies.consolidation.replay import box_row, run
from folding_demo.studies.consolidation.reporting import coverage_rows
from folding_demo.studies.stowage.rffqm_stop_control import activation


def test_exact_archive_selection_retains_distinct_milestones_and_reused_designs():
    entries={e['id']:e for e in load_registry()['designs']}
    assert len(entries)==11
    expected={'rffqm_4x4_a_45':('4x4_A_45_rank_1',91.147284096),
              'rffqm_4x4_a_50':('4x4_A_50_rank_1',97.700885968),
              'rffqm_4x4_b2_45_50':('4x4_B2_50_rank_1',91.962934141),
              'rffqm_4x6_a_endpoint':('A_50_confirm_1',75.717461535),
              'rffqm_4x6_t2_endpoint':('T2_50_confirm_1',69.566265570)}
    for name,(label,area) in expected.items():
        e=entries[name];r=record(e['source']);assert r['label']==label
        d=resolve(e)
        assert 100*d['archived_evaluation']['measurements']['folded']['projected_rectangle_area']==pytest.approx(area,abs=1e-8)
        assert d['original'].coverage_target==(4.,3.)
    b2=entries['rffqm_4x4_b2_45_50']
    assert b2['roles']==['coverage_4x4_45','coverage_4x4_50']
    g=resolve(entries['rffqm_4x4_bottom_offsets_g'])
    later=resolve(entries['rffqm_4x4_general_best'])
    assert g['aliases_checked'][0]['max_coordinate_error']==0
    assert g['archived_evaluation']['measurements']['material_area'] != later['archived_evaluation']['measurements']['material_area']


def test_selectors_reject_ambiguous_or_missing_archive_records():
    rows=[{'label':'winner','x':[1.]},{'label':'winner','x':[2.]}]
    with pytest.raises(ValueError,match='matched 2'):
        select(rows,[{'label':'winner'}])
    with pytest.raises(ValueError,match='matched 0'):
        select(rows,[{'label':'missing'}])


def test_wrong_alias_and_changed_folding_mode_are_not_silently_merged():
    e=copy.deepcopy(next(e for e in load_registry()['designs'] if e['id']=='rffqm_4x6_a_endpoint'))
    e['aliases'][0]['source']['selector']=['controls','T2']
    with pytest.raises(ValueError,match='Alias design mismatch'):
        resolve(e)


def test_tall_verified_height_witness_is_not_accepted_for_capped_benchmark():
    box={'width':1.2,'length':.6,'height':1.074758,'footprint':.72}
    r=box_row('fallback','input_refined_3deg',box,True,True)
    assert r['height_margin_cm']<0 and not r['accepted_for_benchmark']
    box['height']=.1
    assert not box_row('candidate','local',box,True,False)['accepted_for_benchmark']
    assert box_row('candidate','local',box,True,True)['accepted_for_benchmark']


def test_reused_b2_has_explicit_separate_benchmark_margins():
    e=next(e for e in load_registry()['designs'] if e['id']=='rffqm_4x4_b2_45_50')
    rows=coverage_rows({'designs':{'b2':{'entry':e,'row':dict(mesh='4x4',folding_mode='B2',coverage_percent=53.0895,endpoint_cm2=91.9629,base_verified=True)}}})
    assert [r['required_coverage_percent'] for r in rows]==[45,50]
    assert rows[0]['coverage_margin_pp']>rows[1]['coverage_margin_pp']>0
    assert all(r['reused_design'] and r['accepted'] for r in rows)


def test_local_error_uses_hinge_factor_and_never_boundary_design_angle():
    # The slow T2 row maps a 3 degree residual to ~0.000359 degrees of input.
    k=.000119484373
    assert np.rad2deg(np.pi-activation(3.,k))==pytest.approx(.000358535,abs=1e-8)
    assert np.rad2deg(activation(3.,1.))==pytest.approx(177.)
    assert activation(0.,k)==np.pi


def test_replay_refuses_to_overwrite_an_existing_output_directory(tmp_path):
    witness=tmp_path/'verification.json';witness.write_text('historical input')
    with pytest.raises(ValueError,match='new, nonexistent'):
        run(tmp_path,1)
    assert witness.read_text()=='historical input'


def test_original_stowage_precision_policy_rebuilds_the_flat_anchor():
    from folding_demo.studies.consolidation.replay import original_input_replay
    from folding_demo.studies.stowage.rffqm_stop_control import FoldReplay
    e=next(e for e in load_registry()['designs'] if e['id']=='rffqm_4x6_t2_endpoint')
    # The stowage alias preserves the original box and original precision decision.
    saved=record(e['aliases'][0]['source'])
    d=resolve(e)
    box,diagnostic=original_input_replay(FoldReplay(saved['design'],d['original']),saved['verification'])
    assert diagnostic['precisions']==(55,85)
    assert diagnostic['maximum_precision_bound_difference_cm']<=1e-9
    assert box['length']*10==pytest.approx(saved['dense_box']['length']*10,abs=1e-10)
    # Float64 passes rigidity but its marched anchor differs at this tight comparison scale.
    assert abs(diagnostic['float64_box']['length']-box['length'])*10>1e-9
