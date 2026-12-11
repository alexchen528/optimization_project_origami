"""Rebuild eleven pinned designs, repeat verification, and generate the synthesis.

conda run --no-capture-output -n origami python -m folding_demo.studies.consolidation.replay --output-dir "$(mktemp -d)/replay"
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
import gzip
import hashlib
import json
from pathlib import Path
import platform
import shlex
import subprocess
import time

import numpy as np
import scipy

from folding_demo.checks import CHECK_ANGLES
from folding_demo.deployment import activation_grid, check_deployment_window
from folding_demo.evaluate import build_model, evaluate_design, feature_constraints, flat_features
from folding_demo.geometry import TOLERANCE, flat_polygon_areas, material_area
from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh
from folding_demo.rffqm_refined_verification import PreciseScreenModel, verify_refined
from folding_demo.rffqm_stowage_box import box_dimensions
from folding_demo.screen_collisions import GAMMAS, RECHECK_OFFSET
from folding_demo.studies.miura.final_baseline_audit import NEAR_GAMMAS, audit_check
from folding_demo.studies.rffqm_modes.rffqm_alternate_repair import check_additional_states
from folding_demo.studies.stowage.rffqm_stop_control import control_box, select_hinges
from folding_demo.studies.stowage.rffqm_stop_sensitivity import prepare, boxes_and_brackets, saved_inputs
from folding_demo.studies.stowage.rffqm_stowage_verify import DENSE
from .registry import REGISTRY, archive, load_registry, resolve

CM = 10.


def discrepancy(name, quantity, actual, reference, *, scale=1., classification=None):
    """Comparison tolerance: 1e-10 normalized geometry scale, distinct from feasibility."""
    tolerance = TOLERANCE * max(scale, abs(actual), abs(reference))
    difference = actual-reference
    return dict(design=name, quantity=quantity, replay=actual, historical=reference,
                difference=difference, tolerance=tolerance, within_tolerance=abs(difference)<=tolerance,
                classification=classification or ('numerical agreement' if abs(difference)<=tolerance
                                                   else 'unresolved discrepancy'))


def metrics(entry, cfg, evaluation, dense, model):
    m = evaluation['measurements']
    f = m['folded']
    features = flat_features(model.flat_vertices, model.faces)
    signed, normalized = feature_constraints(features, cfg)
    floor = cfg.min_coverage
    result = dict(design_id=entry['id'], mesh=f'{cfg.panel_rows}x{cfg.panel_columns}',
                  design_family=entry['design_family'], folding_mode=entry['folding_mode'],
                  roles=';'.join(entry['roles']), sheet_cm2=100*m['material_area'],
                  endpoint_x_cm=CM*f['projected_width'], endpoint_y_cm=CM*f['projected_length'],
                  endpoint_cm2=100*f['projected_rectangle_area'], endpoint_z_cm=CM*f['normal_extent'],
                  minimum_deployed_x_cm=dense['worst_width']['centimeters'],
                  minimum_deployed_y_cm=dense['worst_length']['centimeters'],
                  coverage_percent=100*dense['worst_coverage']['value'],
                  required_coverage_percent=None if floor is None else 100*floor,
                  coverage_margin_pp=None if floor is None else 100*(dense['worst_coverage']['value']-floor),
                  material_margin_cm2=100*evaluation['constraint_margins']['material_area'],
                  x_margin_cm=CM*dense['worst_width']['signed_margin'],
                  y_margin_cm=CM*dense['worst_length']['signed_margin'])
    for kind, multiplier in [('edge', CM), ('corner', 180/np.pi)]:
        for side in ('lower', 'upper'):
            result[f'{kind}_{side}_margin_'+('cm' if kind=='edge' else 'deg')] = multiplier*min(
                v for k,v in signed.items() if f'_{kind}_' in k and k.endswith(side))
    result['panel_max_normalized_violation'] = max(0., -min(normalized.values()))
    # Keep exact negative panel margins visible; acceptance uses original normalized tolerance.
    result['original_deployment_passed'] = dense['passed']
    result['original_numerically_feasible'] = evaluation['numerically_feasible']
    return result


def replay_base(entry):
    d = resolve(entry)
    x, cfg = d['x'], d['original']
    if entry['representation'] in ('baseline_case', 'angles_case'):
        verification = verify_refined(x, cfg)
        evaluation, dense = verification['evaluation'], verification['dense_deployment']
    else:
        verification = verify_refined(x, cfg)
        evaluation, dense = verification['evaluation'], verification['dense_deployment']
    if not verification['passed']:
        return dict(entry=entry,x=x,original_config=asdict(cfg),solve_config=asdict(d['guarded']),
                    verification=verification,evaluation=evaluation,dense_deployment=dense,
                    failure=f'{entry["id"]} failed replay: {verification["rejection_stage"]}')
    model = build_model(x, cfg)
    # Evaluator verifies exact-pi coplanarity. No epsilon endpoint substitution.
    row = metrics(entry, cfg, evaluation, dense, model)
    row['base_verified'] = verification['passed']
    legacy = verification.get('legacy', verification)
    row['geometry_verified'] = verification['passed']
    row['standard_collision_status'] = (verification.get('standard') or {}).get('status',legacy['standard_collision_status'])
    row['near_closure_collision_status'] = (verification.get('near') or {}).get('status',legacy['near_closure_status'])
    precise = verification.get('precision_path')
    row['precision_recheck'] = 'passed' if precise and precise['passed'] else 'not_required'
    row['strict_panel_limits_met'] = row['panel_max_normalized_violation'] == 0
    old = d['archived_evaluation']['measurements']
    comparisons = [discrepancy(entry['id'], 'endpoint_cm2', row['endpoint_cm2'],
                              100*old['folded']['projected_rectangle_area'], scale=100),
                   discrepancy(entry['id'], 'sheet_cm2', row['sheet_cm2'],100*old['material_area'],scale=100)]
    for quantity, key in [('minimum_deployed_x_cm', 'worst_width'), ('minimum_deployed_y_cm', 'worst_length')]:
        comparisons.append(discrepancy(entry['id'], quantity, row[quantity],
                                      d['archived_deployment'][key]['centimeters'], scale=CM))
    if 'worst_coverage' in d['archived_deployment']:
        comparisons.append(discrepancy(entry['id'], 'coverage_percent', row['coverage_percent'],
                                      100*d['archived_deployment']['worst_coverage']['value'], scale=100))
    triangulated = material_area(model.flat_vertices, model.faces)
    shoelace = float(sum(flat_polygon_areas(model.flat_vertices, model.faces)))
    area_check = discrepancy(entry['id'], 'triangles_minus_shoelace_cm2',100*triangulated,100*shoelace,scale=100)
    if not area_check['within_tolerance']:
        raise RuntimeError(f'Material cross-check failed: {entry["id"]}')
    guard = evaluate_design(x, d['guarded'])
    print(f'{entry["id"]}: {row["endpoint_cm2"]:.9f} cm2; base verified', flush=True)
    return dict(entry=entry, x=x, original_config=asdict(cfg), solve_config=asdict(d['guarded']),
                aliases_checked=d['aliases_checked'], verification=verification, evaluation=evaluation,
                dense_deployment=dense, solve_guard_evaluation=guard, material_cross_check=area_check,
                row=row, comparisons=comparisons)


def box_row(id, convention, box, base_verified, collision_passed, *, epsilon=None, height_required=True):
    height = CM*box['height']
    fits = height <= 4.
    accepted = bool(base_verified and collision_passed and (fits or not height_required))
    return dict(design_id=id, convention=convention, epsilon_degrees=epsilon,
                x_cm=CM*box['width'], y_cm=CM*box['length'], height_cm=height,
                area_cm2=100*box['footprint'], height_limit_cm=4. if height_required else None,
                height_margin_cm=4.-height, meets_height_limit=fits,
                base_verified=base_verified, stopping_collision_passed=collision_passed,
                accepted_for_benchmark=accepted)



def original_input_replay(replay, archived_verification):
    """Repeat the archived box's precision policy, separately from local-control float64."""
    ordinary = replay.box(DENSE)
    if not archived_verification.get('precision_path'):
        return ordinary, dict(policy='float64', float64_box=ordinary)
    boxes=[]
    for digits in PRECISIONS:
        mesh = replay.high if digits == PRECISIONS[-1] else PreciseMesh(replay.point['x'],replay.model,digits)
        precise = PreciseScreenModel(replay.model,mesh,{})
        boxes.append(box_dimensions(precise,DENSE,details=True))
    bounds = [b['lower']+b['upper'] for b in boxes]
    np.testing.assert_allclose(bounds[0],bounds[1],rtol=0,atol=TOLERANCE)
    return boxes[-1], dict(policy='all states independently rebuilt at 55/85 digits, as in original stowage verification',
                          float64_box=ordinary, precisions=PRECISIONS,
                          bounds_cm=[[CM*v for v in b] for b in bounds],
                          maximum_precision_bound_difference_cm=CM*float(np.max(abs(np.array(bounds[0])-bounds[1]))))

def replay_stopping(registry, bases, executor):
    # Existing refined stopping routines rebuild the four fixed patterns and all extrema.
    saved, previous, _, source = saved_inputs()
    details, sweeps, modes = prepare(saved, previous)
    crossing = boxes_and_brackets(details, sweeps, modes)
    by_name = {role.removeprefix('final_stop_audit_'):e for e in registry['designs']
               for role in e['roles'] if role.startswith('final_stop_audit_')}
    jobs = []
    for name, d in details.items():
        entry = by_name[name]
        d['design_id'] = entry['id']
        replay = sweeps[name].replay
        choices, _ = select_hinges(replay.creases,replay.k,(4,6),replay.high.input_crease)
        saved_record = next(r for n,_,r in saved if n == name)
        original, precision_policy = original_input_replay(replay,saved_record['verification'])
        refined = control_box(replay, choices['input'], rapid=d['mode']=='T2')
        # Recheck the original grid as well as refined input and sensitivity states.
        angles = sorted({*map(float,DENSE), *(s['gamma_radians'] for s in refined['samples']),
                         *d['sample_activations_radians']})
        d['original_input_box'] = original
        d['original_input_precision'] = precision_policy
        d['refined_input'] = refined
        d['all_stopping_activations_radians'] = angles
        d['float64_escalations'] = replay.precision_replays
        jobs.append((entry, d, bases[entry['id']]['verification']))
    checked = list(executor.map(check_stopping, jobs))
    rows, comparisons = [], []
    historical = archive('outputs/rffqm_stop_sensitivity/verification.json.gz',
                         by_name['A_saved']['aliases'][-1]['source']['revision'],
                         by_name['A_saved']['aliases'][-1]['source']['sha256'])
    for (entry, d, _), check in zip(jobs, checked, strict=True):
        name = next(n for n,e in by_name.items() if e['id']==entry['id'])
        d['stopping_verification'] = check
        passed = check['passed']
        rows.append(box_row(entry['id'], 'input_original_0.01deg_grid', d['original_input_box'], True, passed))
        rows.append(box_row(entry['id'], 'input_refined_3deg', d['refined_input']['box'], True, passed))
        for b in d['boxes']:
            rows.append(box_row(entry['id'], 'perimeter_3deg_plus_epsilon', b['box'], True, passed,
                                epsilon=b['epsilon_degrees']))
        old = historical['designs'][name]
        for key, factor in [('width',CM),('length',CM),('height',CM),('footprint',100)]:
            diagnostic = discrepancy(entry['id'], 'float64_vs_original_precision_'+key,
                                     factor*d['original_input_precision']['float64_box'][key],
                                     factor*d['original_input_box'][key],scale=factor)
            if not diagnostic['within_tolerance']:
                diagnostic['classification'] = 'changed sampling or numerical precision'
                diagnostic['explanation'] = 'Float64 marched flat anchor versus independently rebuilt 55/85-digit anchor; original precision policy reproduced on all 301 states'
            comparisons.append(diagnostic)
        saved_record = next(r for n,_,r in saved if n == name)
        for key, factor in [('width',CM),('length',CM),('height',CM),('footprint',100)]:
            comparisons.append(discrepancy(entry['id'], 'original_input_'+key,
                                          factor*d['original_input_box'][key],
                                          factor*saved_record['dense_box'][key],scale=factor))
        for b in d['boxes']:
            match = next((v for v in old['boxes'] if v['epsilon_degrees']==b['epsilon_degrees']),None)
            if match:
                for key, factor in [('footprint',100),('height',CM)]:
                    comparisons.append(discrepancy(entry['id'], f'perimeter_epsilon_{b["epsilon_degrees"]}_{key}',
                                                  factor*b['box'][key],factor*match['box'][key],scale=factor))
        prior = previous[name]['controls']['input']['box']
        for key, factor in [('footprint',100),('height',CM)]:
            comparisons.append(discrepancy(entry['id'], 'refined_input_'+key,
                                          factor*d['refined_input']['box'][key],factor*prior[key],scale=factor))
    return dict(source=source, designs=details, crossing=crossing, rows=rows, comparisons=comparisons)


def check_stopping(job):
    entry, d, base = job
    resolved = resolve(entry)
    p = dict(x=resolved['x'], boundary_signs=resolved['original'].boundary_signs,
             interior_signs=resolved['original'].interior_signs, rotation_signs=resolved['original'].rotation_signs)
    verification = dict(base)
    extra = check_additional_states(verification,p,resolved['original'],d['all_stopping_activations_radians'])
    print(f'{entry["id"]}: {len(extra)} additional stopping states; passed={verification["passed"]}',flush=True)
    return dict(passed=verification['passed'], rejection_stage=verification['rejection_stage'],
                extra_activations_radians=extra, screen=verification.get('additional_collision'),
                precision_path=verification.get('additional_precision_path'), reused_historical_states=0)


def implementation_hashes():
    files = [*Path(REPOSITORY_ROOT/'folding_demo').rglob('*.py'), REGISTRY]
    return {str(p.relative_to(REPOSITORY_ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}


def run(output, workers):
    if output.exists():
        raise ValueError('Use a new, nonexistent output directory to preserve saved evidence')
    registry = load_registry()
    # Resolve every source and alias before starting costly work or writing outputs.
    for entry in registry['designs']:
        resolve(entry)
    output.mkdir(parents=True)
    started = time.perf_counter()
    command = 'conda run --no-capture-output -n origami python -m folding_demo.studies.consolidation.replay '+shlex.join(
        ['--workers',str(workers),'--output-dir',str(output)])
    report = dict(registry=registry, registry_sha256=hashlib.sha256(REGISTRY.read_bytes()).hexdigest(),
                  command=command, starting_commit=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),
                  working_tree_at_replay=subprocess.check_output(['git','status','--porcelain=v1'],text=True),
                  implementation_sha256=implementation_hashes(),runtime=dict(python=platform.python_version(),
                  numpy=np.__version__,scipy=scipy.__version__), historical_cache_reuse=False,
                  protocol=dict(deployment_gammas_radians=activation_grid(5.,401),
                                geometry_gammas_radians=CHECK_ANGLES.tolist(),
                                standard_collision_gammas_radians=GAMMAS.tolist(),
                                near_closure_gammas_radians=NEAR_GAMMAS.tolist(),
                                collision_recheck_offset_radians=RECHECK_OFFSET,
                                geometry_tolerance=TOLERANCE,precision_digits=PRECISIONS,
                                input_original_gammas_radians=DENSE))
    with ProcessPoolExecutor(workers) as executor:
        report['designs'] = {}
        for result in executor.map(replay_base,registry['designs']):
            report['designs'][result['entry']['id']] = result
            # Preserve every completed verification, including failed witnesses.
            save_json(output/'base_replay.json.gz',report)
        failures=[d['failure'] for d in report['designs'].values() if d.get('failure')]
        if failures:
            raise RuntimeError('; '.join(failures)+'; raw evidence is in base_replay.json.gz')
        report['stopping'] = replay_stopping(registry,report['designs'],executor)
    report['elapsed_seconds'] = time.perf_counter()-started
    report['comparisons'] = [r for d in report['designs'].values() for r in d['comparisons']]+report['stopping']['comparisons']
    report['unresolved_discrepancies'] = [r for r in report['comparisons'] if not r['within_tolerance'] and r['classification']=='unresolved discrepancy']
    save_json(output/'replay.json.gz',report)
    from .reporting import save
    save(report,output)
    if report['unresolved_discrepancies'] or not all(d['stopping_verification']['passed'] for d in report['stopping']['designs'].values()):
        raise RuntimeError('Consolidated report contains an unresolved discrepancy or stopping verification failure')
    print(f'Replay and synthesis saved to {output}',flush=True)


def save_json(path, data):
    with gzip.open(path,'wt',encoding='utf-8') as f:
        json.dump(data,f,allow_nan=False,separators=(',',':'))
        f.write('\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    if args.workers<1:
        parser.error('Use at least one worker')
    run(args.output_dir,args.workers)


if __name__=='__main__':
    main()
