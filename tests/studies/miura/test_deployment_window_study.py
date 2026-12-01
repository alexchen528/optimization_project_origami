"""Activation grids, guarded inequalities, dense rejection and one-round refinement."""

from dataclasses import replace
import json

import numpy as np
import pytest

import folding_demo.studies.miura.deployment_window_study as study
from folding_demo.config import UniformMiuraConfig
from folding_demo.deployment import activation_grid, check_deployment_window
from folding_demo.evaluate import evaluate_design, parameters_dict
from folding_demo.studies.miura.material_budget_sweep import predetermined_starts

CAP = 10.48379401448461
STARTS = predetermined_starts((0.5, 1.55, float(np.pi / 3)))


def test_activation_grid_sizes_endpoints_center_and_guarded_configs():
    for h in study.ACTIVATION_HALF_WIDTHS:
        coarse, dense = activation_grid(h, 5), activation_grid(h, 401)
        assert len(coarse) == (1 if h == 0 else 5)
        assert len(dense) == (1 if h == 0 else 401)
        assert np.pi / 2 in coarse and np.pi / 2 in dense
        assert coarse[0] == dense[0] == np.pi / 2 - np.deg2rad(h)
        assert coarse[-1] == dense[-1] == np.pi / 2 + np.deg2rad(h)
        for setting in study.DESIGN_SETTINGS:
            for start in STARTS:
                cfg = study.study_config(setting, h, CAP, start)
                original = study.study_config(setting, h, CAP, start, guarded=False)
                assert cfg.max_material_area == CAP * (1 - 5e-6)
                assert cfg.min_width == 4 * (1 + 5e-6) and cfg.min_length == 3 * (1 + 5e-6)
                assert (original.min_width, original.min_length, original.max_material_area) == (4, 3, CAP)
                assert cfg.initial[:3] == (start["uniform_parameters"]["a"], start["uniform_parameters"]["b"],
                                           start["uniform_parameters"]["alpha_radians"])
                assert cfg.bounds[:3] == UniformMiuraConfig.bounds
                assert cfg.deployment_gammas == coarse
                if setting["design_delta_bound_degrees"]:
                    assert cfg.initial[3] == 0
                    assert cfg.bounds[3] == (-np.deg2rad(setting["design_delta_bound_degrees"]),
                                              np.deg2rad(setting["design_delta_bound_degrees"]))
    for invalid in (-1, 90, np.nan):
        with pytest.raises(ValueError):
            activation_grid(invalid, 5)


def test_separate_inequality_for_each_activation_sample_preserves_nominal_api():
    start = {"uniform_parameters": parameters_dict((1, 1, np.pi / 3))}
    for h, count in ((0, 259), (3, 267), (5, 267)):
        cfg = study.study_config(study.DESIGN_SETTINGS[0], h, 16, start)
        e = evaluate_design(cfg.initial, cfg)
        assert e["geometry_valid"]
        assert len(e["normalized_constraints"]) == count
        samples = e["measurements"]["deployment_samples"]
        for i, sample in enumerate(samples):
            assert e["normalized_constraints"][f"activation_sample_{i}_width"] == sample["projected_width"] / cfg.min_width - 1
            assert e["normalized_constraints"][f"activation_sample_{i}_length"] == sample["projected_length"] / cfg.min_length - 1
        center = samples[len(samples) // 2]
        assert e["measurements"]["deployed"]["projected_length"] == center["projected_length"]
    legacy = evaluate_design((1, 1, np.pi / 3))
    assert "deployment_samples" not in legacy["measurements"]
    assert "deployed_width" in legacy["normalized_constraints"]


def test_dense_window_measurements_report_raw_worst_spans_and_angles():
    cfg = UniformMiuraConfig(enforce_panel_limits=True)
    x = (0.5, 1.5, np.pi / 3)
    dense = check_deployment_window(x, cfg, 3)
    assert dense["samples_requested"] == dense["samples_successfully_checked"] == 401
    for dimension in ("width", "length"):
        row = min(dense["states"], key=lambda s: s[f"deployed_{dimension}"])
        assert dense[f"worst_{dimension}"]["value"] == row[f"deployed_{dimension}"]
        assert dense[f"worst_{dimension}"]["activation_gamma_radians"] == row["activation_gamma_radians"]
    assert not dense["passed"]
    assert dense["worst_violation"]["signed_margin"] < 0
    assert check_deployment_window((1, 1, np.pi / 3), cfg, 0)["samples_requested"] == 1


def dense_stub(passed, gamma=91.234, margin=-0.001):
    value = {"value": 4.4, "centimeters": 44.0, "activation_gamma_radians": np.deg2rad(gamma),
             "activation_gamma_degrees": gamma, "signed_margin": 0.4, "normalized_margin": 0.1}
    violation = {**value, "dimension": "length", "signed_margin": margin, "normalized_margin": margin}
    return {"passed": passed, "worst_width": value, "worst_length": value,
            "worst_violation": None if passed else violation, "states": []}


def test_dense_failure_records_off_grid_angle_and_checks_next_candidate(monkeypatch):
    start = {"start_id": 1, "uniform_parameters": parameters_dict((1, 1, np.pi / 3))}
    cfg = study.study_config(study.DESIGN_SETTINGS[0], 3, 16, start)
    rows = [{"evaluation_index": i, "numerically_feasible": True,
             "parameters": parameters_dict(cfg.initial), "folded_footprint": float(i)} for i in (1, 2)]
    runs = [{"start_id": 1, "solve_round": 0, "optimization": {"evaluation_trace": rows}}]
    values = iter((dense_stub(False), dense_stub(True)))
    monkeypatch.setattr(study, "check_deployment_window", lambda *args: next(values))
    monkeypatch.setattr(study, "verify_candidate", lambda *args: {"passed": True,
                        "collision_screen": {"status": "no_flagged_events_at_sampled_states"}})
    result = study.verify_window_pool(runs, study.DESIGN_SETTINGS[0], 3, 16, [start], cfg.deployment_gammas)
    assert result["winner"]["rank"] == 2
    assert result["rejected_candidates"] == 1
    first = result["candidate_checks"][0]
    assert first["rejection_stage"] == "dense_deployment" and first["missed_deployment_violation"]
    assert first["dense_deployment"]["worst_violation"]["activation_gamma_degrees"] == 91.234


def test_original_threshold_checks_expose_even_tolerance_level_shortfalls():
    x = (1, 1, np.pi / 3)
    seed = evaluate_design(x)
    # A tiny negative span margin is numerically feasible but fails the strict
    # original-threshold coverage rule used after guarded optimization.
    cfg = replace(UniformMiuraConfig(), min_length=seed["measurements"]["deployed"]["projected_length"] * (1 + 1e-8))
    dense = check_deployment_window(x, cfg, 0)
    assert dense["numerically_feasible_at_existing_tolerance"] and not dense["passed"]
    assert dense["worst_length"]["signed_margin"] < 0

    cap = seed["measurements"]["material_area"] * (1 - 1e-8)
    rows = [{"evaluation_index": 1, "numerically_feasible": True,
             "parameters": parameters_dict(x), "folded_footprint": 2.6}]
    runs = [{"start_id": 1, "solve_round": 0, "optimization": {"evaluation_trace": rows}}]
    result = study.verify_window_pool(runs, study.DESIGN_SETTINGS[0], 0, cap, STARTS, activation_grid(0, 5))
    assert result["winner"] is None
    check = result["candidate_checks"][0]
    assert check["original_evaluation"]["numerically_feasible"]
    assert check["rejection_stage"] == "original_material_cap"


@pytest.mark.parametrize("second_round_passes", [True, False])
def test_only_one_documented_refinement_round_with_five_fixed_starts(monkeypatch, second_round_passes):
    solve_calls, verify_calls = [], []

    def solve(setting, h, cap, starts, angles, round_id, progress):
        solve_calls.append((round_id, tuple(angles), [s["start_id"] for s in starts]))
        return [{"start_id": s["start_id"]} for s in starts]

    def verify(*args):
        verify_calls.append(True)
        if len(verify_calls) == 1:
            return {"winner": None, "status": "missing_verified_winner", "candidate_checks": [
                {"missed_deployment_violation": True, "dense_deployment": dense_stub(False)}]}
        return {"winner": {"test": True} if second_round_passes else None,
                "status": "verified_winner_found" if second_round_passes else "missing_verified_winner", "candidate_checks": []}

    monkeypatch.setattr(study, "solve_round", solve)
    monkeypatch.setattr(study, "verify_window_pool", verify)
    result = study.run_cell(study.DESIGN_SETTINGS[1], 3, CAP, STARTS)
    assert len(solve_calls) == len(verify_calls) == 2
    assert solve_calls[0][0] == 0 and solve_calls[1][0] == 1
    assert len(solve_calls[0][1]) == 5 and len(solve_calls[1][1]) == 6
    assert solve_calls[0][2] == solve_calls[1][2] == [1, 2, 3, 4, 5]
    assert np.deg2rad(91.234) in solve_calls[1][1]
    assert len(result["planned_runs"]) == len(result["refinement"]["runs"]) == 5
    assert (result["winner"] is not None) == second_round_passes


def test_no_refinement_without_a_missed_dense_violation(monkeypatch):
    monkeypatch.setattr(study, "solve_round", lambda *args: [{"start_id": s["start_id"]} for s in STARTS])
    monkeypatch.setattr(study, "verify_window_pool", lambda *args: {
        "winner": None, "status": "missing_verified_winner", "candidate_checks": []})
    result = study.run_cell(study.DESIGN_SETTINGS[0], 3, CAP, STARTS)
    assert result["winner"] is None and result["refinement"] is None


def test_study_schedules_sixty_planned_solves_and_preserves_source(monkeypatch, tmp_path):
    path = tmp_path / "material.json"
    path.write_text(json.dumps({"material_caps": [CAP], "starts": STARTS}))
    original = path.read_bytes()
    seen = []

    def cell(setting, h, cap, starts, progress):
        seen.append((setting["id"], h, cap))
        return {"design_setting": setting, "activation_half_width_degrees": h,
                "planned_runs": [{"optimization": {"runtime": {}, "upstream_commit": "test"}} for _ in starts],
                "refinement": None, "winner": None}

    monkeypatch.setattr(study, "run_cell", cell)
    monkeypatch.setattr(study, "nominal_reference_windows", lambda *args: [])
    report = study.run_study(path)
    assert len(seen) == 12
    assert report["planned_solve_count"] == 60 and report["refinement_solve_count"] == 0
    assert report["original_material_cap"] == CAP
    assert report["source_report"]["input_unchanged"] and path.read_bytes() == original
    assert all(c["footprint_penalty_relative_to_own_nominal_percent"] is None for c in report["cells"])


def test_comparisons_use_own_nominal_and_same_window_uniform():
    cells = []
    for i, setting in enumerate(study.DESIGN_SETTINGS):
        for h in study.ACTIVATION_HALF_WIDTHS:
            area = 2 - 0.2 * i + 0.01 * h
            cells.append({"design_setting": setting, "activation_half_width_degrees": h,
                          "winner": {"folded_footprint": area, "folded_footprint_cm2": area * 100}})
    study.add_comparisons(cells)
    c = next(c for c in cells if c["design_setting"]["id"] == "nonuniform_delta_5" and c["activation_half_width_degrees"] == 5)
    assert c["footprint_penalty_relative_to_own_nominal_percent"] == pytest.approx(100 * (1.85 / 1.8 - 1))
    assert c["footprint_savings_vs_same_window_uniform_percent"] == pytest.approx(100 * (1 - 1.85 / 2.05))


def test_failed_solver_is_retained_in_per_start_records(monkeypatch):
    seen = []

    def optimize(cfg):
        seen.append(cfg)
        e = evaluate_design(cfg.initial, cfg)
        return {"initial_design": e, "solver": {"success": False, "status": 8},
                "evaluation_trace": [], "search_evaluation_counts": {"numerically_feasible": 0}}

    monkeypatch.setattr(study, "optimize_design", optimize)
    runs = study.solve_round(study.DESIGN_SETTINGS[3], 5, CAP, STARTS, activation_grid(5, 5), 0)
    assert len(runs) == len(seen) == 5
    assert all(not r["optimization"]["solver"]["success"] and r["best_guarded_numerically_feasible_area"] is None for r in runs)
    assert all(cfg.initial[3] == 0 for cfg in seen)
