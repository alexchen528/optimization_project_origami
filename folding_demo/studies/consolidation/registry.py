"""Resolve pinned archive records without copying or rounding design vectors."""

from dataclasses import asdict
from functools import cache
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from folding_demo.evaluate import build_model
from folding_demo.output_paths import REPOSITORY_ROOT
from folding_demo.studies.miura.final_baseline_audit import family_config
from folding_demo.studies.rffqm_modes.rffqm_boundary_angles import family_configs
from folding_demo.studies.rffqm_modes.rffqm_boundary_followup import config_for
from folding_demo.studies.rffqm_modes.rffqm_layout_transfer_inputs import layout_configs

REGISTRY = Path(__file__).with_name('design_registry.json')


def select(data, selector):
    """A selector traverses keys or matches exactly one record by named fields."""
    for step in selector:
        if isinstance(step, dict):
            rows = [r for r in data if all(r.get(k) == v for k, v in step.items())]
            if len(rows) != 1:
                raise ValueError(f'Selector {step} matched {len(rows)} records')
            data = rows[0]
        else:
            data = data[step]
    return data


@cache
def archive(path, revision, sha256):
    raw = (REPOSITORY_ROOT / path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha256:
        raise ValueError(f'Archive hash mismatch: {path}')
    pinned = subprocess.check_output(['git', 'show', f'{revision}:{path}'], cwd=REPOSITORY_ROOT)
    if raw != pinned:
        raise ValueError(f'Archive revision mismatch: {path}')
    return json.loads(gzip.decompress(raw) if path.endswith('.gz') else raw)


def record(source):
    return select(archive(source['path'], source['revision'], source['sha256']), source['selector'])


def load_registry():
    registry = json.loads(REGISTRY.read_text())
    ids = [e['id'] for e in registry['designs']]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate registry identity')
    return registry


def unpack(entry, source=None, representation=None):
    source = source or entry['source']
    kind = representation or entry['representation']
    r = record(source)
    if kind == 'baseline_case':
        x = r['winner']['x']
        original, guarded = family_config(r['cap_cm2']/100, r['window_half_width_deg'],
                                          r['delta_limit_deg'], r['family'])
        verified = r['winner']['verification']
    elif kind in ('angles_case', 'left_offsets_case'):
        original, guarded = family_configs('G' if kind == 'angles_case' else 'H')
        x, verified = r['winner']['x'], r['winner']['verification']
    else:
        p = r['point'] if kind == 'sensitivity_record' else r['design']
        x = p['x']
        floor = entry['original_requirements']['coverage_floor']
        original, guarded = (config_for(p, c) for c in layout_configs(entry['mesh'][1], floor))
        verified = r['base_verification'] if kind == 'sensitivity_record' else r['verification']
    if kind in ('baseline_case', 'angles_case', 'left_offsets_case'):
        # Check constructors against the saved original and solve requirements.
        for cfg, key in ((original, 'original_config'), (guarded, 'guarded_config')):
            for name, value in asdict(cfg).items():
                if name in r[key]:
                    if json.dumps(value) != json.dumps(r[key][name]):
                        raise ValueError(f'Changed archived config {entry["id"]}: {name}')
        evaluation = verified['original_verification']['original_evaluation']
        dense = verified['original_verification']['dense_deployment']
    else:
        evaluation, dense = verified['evaluation'], verified['dense_deployment']
    if not verified['passed']:
        raise ValueError(f'Selected archive record was not verified: {entry["id"]}')
    return dict(x=tuple(x), original=original, guarded=guarded, archived_evaluation=evaluation,
                archived_deployment=dense, archived_verification=verified)


def resolve(entry):
    resolved = unpack(entry)
    alias_checks = []
    for alias in entry['aliases']:
        other = unpack(entry, alias['source'], alias['representation'])
        # H adds six zero offsets to G. Other aliases use identical absolute inputs.
        if alias['representation'] == 'left_offsets_case':
            if other['x'][:len(resolved['x'])] != resolved['x'] or any(other['x'][len(resolved['x']):]):
                raise ValueError('G/H transfer changed full-precision geometry')
        elif other['x'] != resolved['x']:
            raise ValueError(f'Alias design mismatch: {entry["id"]} / {alias["role"]}')
        a, b = (build_model(p['x'], p['original']) for p in (resolved, other))
        errors = [float(np.max(abs(a.fold(g)-b.fold(g)))) for g in (0., np.pi/2, np.deg2rad(179.91773), np.pi)]
        if max(errors) > 1e-12:
            raise ValueError(f'Alias motion mismatch: {entry["id"]}')
        alias_checks.append(dict(role=alias['role'], max_coordinate_error= max(errors)))
    return {**resolved, 'aliases_checked': alias_checks}
