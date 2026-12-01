import json

import numpy as np
import pytest

from folding_demo.studies.rffqm_modes import rffqm_mode_coverage as study
from folding_demo.evaluate import evaluate_design


def test_coverage_floor_preserves_general_boundary_constraints():
    evidence = json.loads(study.FOLLOWUP.read_text())
    design = next(m["winner"]["design"] for m in evidence["modes"] if m["mode"] == "B2")
    original, guarded = study.coverage_configs(.53)
    assert original.coverage_target == (4., 3.)
    assert original.min_width == 4. and original.min_length == 3.
    assert 100*original.max_material_area == pytest.approx(1048.379401448461)
    assert guarded.min_coverage == pytest.approx(.53*(1+study.RELATIVE_GUARD))
    row = evaluate_design(design["x"], study.config_for(design, guarded))
    assert row["numerically_feasible"]
    measurements = row["measurements"]
    coverages = [s["coverage"] for s in measurements["deployment_samples"]]
    assert len(coverages) == 5 and min(coverages) > .53
    assert len(guarded.variable_names) == 26
    for i,value in enumerate(coverages):
        assert row["constraint_margins"][f"activation_sample_{i}_coverage"] == value-guarded.min_coverage
    target = np.array(measurements["coverage_target_bounds"])
    np.testing.assert_allclose(target[1]-target[0], [4., 3.], atol=1e-14)


def test_verified_transfer_uses_strict_true_floor():
    def record(value, passed):
        return {"verification": {"passed": passed, "dense_deployment": {"worst_coverage": {"value": value}}}}
    exact = record(.5, True)
    assert study.passing_at([exact, record(.499999, True), record(.501, False)], .5) == [exact]


def test_off_grid_minimum_adds_activation_and_retries(monkeypatch):
    gamma = np.deg2rad(93.7)
    minimum = {"activation_gamma_radians": gamma, "value": .499, "signed_margin": -.001}
    design = {"x": tuple(range(26))}
    attempted = []

    def run_batch(specs, executor, verified):
        spec, = specs
        attempted.append(spec["solve_angles"])
        spec["checks"] = ([{"label": "miss", "design": design,
                            "verification": {"dense_deployment": {"worst_coverage": minimum}}}]
                          if len(attempted) == 1 else [])
        spec["numerical_best"] = None

    monkeypatch.setattr(study, "render_rounds", run_batch)
    monkeypatch.setattr(study, "starts_for_cell", lambda *a, **k: [design])
    result = []
    study.optimize_wave([{"id": "A", "starts": 1, "budget": 2, "seed_offset": 0}], .5,
                        result, {"A": []}, None, 0)
    assert len(attempted) == 2
    assert attempted[1] == tuple(sorted((*attempted[0], gamma)))
    assert result[0]["rounds"][1]["missed_candidate"] == "miss"
