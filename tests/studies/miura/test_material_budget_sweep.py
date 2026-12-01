"""Fixed paired starts, common panel limits, pooled origins, and raw margins."""

from dataclasses import replace
import json

import numpy as np
import pytest

import folding_demo.studies.miura.material_budget_sweep as sweep
from folding_demo.config import NonuniformMiuraConfig, UniformMiuraConfig
from folding_demo.evaluate import evaluate_design, parameters_dict, parameters_vector


def test_prescribed_starts_and_identical_family_panel_constraints():
    base = (0.5, 1.55, np.pi / 3)
    starts = sweep.predetermined_starts(base)
    values = [parameters_vector(s["uniform_parameters"]) for s in starts]
    assert values == [base, (1, 1, np.pi / 3), (base[0], base[1], base[2] - np.deg2rad(5)),
                      (base[0], base[1], base[2] + np.deg2rad(5)), (1.1 * base[0], 0.9 * base[1], base[2])]
    for start in starts:
        for cap in (10.75, 11, 11.5, 16):
            u, n = (sweep.config_for(f, cap, start) for f in sweep.FAMILIES)
            assert u.initial == n.initial[:3] and n.initial[3] == 0
            assert u.enforce_panel_limits and n.enforce_panel_limits
            eu, en = evaluate_design(u.initial, u), evaluate_design(n.initial, n)
            assert len(eu["normalized_constraints"]) == len(en["normalized_constraints"]) == 259
            assert eu["normalized_constraints"] == en["normalized_constraints"]
            assert eu["measurements"] == en["measurements"]


def test_tolerance_level_slack_and_deployment_violations_are_not_rounded():
    cfg = NonuniformMiuraConfig()
    initial = evaluate_design(cfg.initial, cfg)
    area = initial["measurements"]["material_area"]
    length = initial["measurements"]["deployed"]["projected_length"]
    cfg = replace(cfg, max_material_area=area / (1 + 0.5e-6), min_length=length / (1 - 0.5e-6))
    e = evaluate_design(cfg.initial, cfg)
    assert e["numerically_feasible"]
    result = sweep.measurement_summary(e, cfg.max_material_area, cfg.feasibility_tolerance)
    assert result["material_area"] == area
    assert result["deployed_length"] == length
    assert result["cap_slack"] == cfg.max_material_area - area < 0
    assert result["physical_requirement_margins"]["deployed_length"] == length - cfg.min_length < 0
    assert result["requirement_shortfalls"]["material_area"] > 0
    assert result["requirement_shortfalls"]["deployed_length"] > 0
    assert result["cap_binding_within_tolerance"]


def test_missing_winner_and_pooled_rejection_origins(monkeypatch):
    cfg = UniformMiuraConfig(enforce_panel_limits=True)
    assert sweep.verify_pool([], cfg)["status"] == "missing_screened_winner"
    e = evaluate_design(cfg.initial, cfg)
    row = {"evaluation_index": 7, "numerically_feasible": True, "parameters": e["parameters"],
           "folded_footprint": e["measurements"]["folded"]["projected_rectangle_area"]}
    runs = [{"start_id": i, "optimization": {"evaluation_trace": [row], "solver": {"success": i == 2},
                                             "solver_returned_point_feasible": True}} for i in (1, 2)]

    def verify(pool, config, progress=None):
        return {"selected_candidate": {"search_evaluation_index": 2, "parameters": e["parameters"],
                                        "collision_status": "no_flagged_events_at_sampled_states"},
                "candidate_checks": [{"search_evaluation_index": i, "evaluation": e, "passed": i == 2,
                                      "reason": None if i == 2 else "Synthetic screen rejection"} for i in (1, 2)]}

    monkeypatch.setattr(sweep, "select_screened_candidate", verify)
    result = sweep.verify_pool(runs, cfg)
    assert result["pool_size"] == 2 and result["pool_unique_parameter_count"] == 1
    assert result["winner"]["start_id"] == 2
    assert result["winner"]["start_evaluation_index"] == 7
    assert result["rejected_candidate_count"] == 1
    assert result["verification"]["candidate_checks"][0]["start_id"] == 1
    assert result["winner"]["winning_start_solver_success"]


def test_fifty_solve_plan_keeps_starts_failures_and_full_precision_cap(monkeypatch, tmp_path):
    # A valid synthetic saved return tests the schedule without asserting an optimum.
    base = (0.5, 1.55, float(np.pi / 3))
    ebase = evaluate_design(base, UniformMiuraConfig(enforce_panel_limits=True))
    area = ebase["measurements"]["folded"]["projected_rectangle_area"]
    uniform = tmp_path / "uniform.json"
    uniform.write_text(json.dumps({"solver": {"success": True, "returned_point": {"parameters": parameters_dict(base)}}}))
    reference = {"parameters": parameters_dict((*base, 0)), "folded_footprint": area}
    benchmark = tmp_path / "benchmark.json"
    benchmark.write_text(json.dumps({"configuration": {"initial": [*base, 0], "max_material_area": 16},
                                    "slsqp": {"verification": {"selected_candidate": reference}},
                                    "summary": {"optimized_uniform_folded_footprint": area,
                                                "slsqp_screened_folded_footprint": area}}))
    originals = [uniform.read_bytes(), benchmark.read_bytes()]
    configurations = []

    def optimize(config):
        configurations.append(config)
        e = evaluate_design(config.initial, config)
        feasible = e["numerically_feasible"]
        # Deliberate failed solver results remain in the report even if a feasible
        # start is available at cap 16.
        success = config.initial[0] != 1.0
        row = {"evaluation_index": 1, "parameters": e["parameters"], "numerically_feasible": feasible,
               "folded_footprint": e["measurements"]["folded"]["projected_rectangle_area"]}
        return {"configuration": config.to_dict(), "initial_design": e,
                "selected_feasible_candidate": e if feasible else None,
                "solver": {"success": success, "status": 0 if success else 9, "message": "Synthetic status"},
                "solver_returned_point_feasible": feasible, "feasible_archive": [row] if feasible else [],
                "evaluation_trace": [row], "search_evaluation_counts": {"numerically_feasible": int(feasible),
                "distinct_design_evaluations": 1, "geometry_failures": 0}, "search_elapsed_seconds": 0.01,
                "verification_elapsed_seconds": 0.02, "runtime": {"test": True}, "upstream_commit": "test"}

    def verify(trace, config, progress=None):
        best = min(trace, key=lambda r: r["folded_footprint"])
        e = evaluate_design(parameters_vector(best["parameters"]), config)
        return {"selected_candidate": {"search_evaluation_index": best["evaluation_index"],
                                        "collision_status": "no_flagged_events_at_sampled_states"},
                "candidate_checks": [{"search_evaluation_index": best["evaluation_index"], "evaluation": e,
                                      "passed": True}], "elapsed_seconds": 0.01}

    monkeypatch.setattr(sweep, "optimize_design", optimize)
    monkeypatch.setattr(sweep, "select_screened_candidate", verify)
    report = sweep.run_sweep(uniform, benchmark)
    assert report["solve_count"] == len(configurations) == 50
    assert report["material_caps"][0] == ebase["measurements"]["material_area"]
    assert report["material_caps"][1:] == [10.75, 11, 11.5, 16]
    for family in sweep.FAMILIES:
        cfgs = [c for c in configurations if c.design_family == f"{family}_miura"]
        assert len(cfgs) == 25
        for i in range(5):
            assert len({c.initial for c in cfgs[i::5]}) == 1
    tight = report["results"][0]["families"]["uniform"]["runs"][1]
    loose = report["results"][-1]["families"]["uniform"]["runs"][1]
    assert not tight["start_numerically_feasible"] and not tight["optimization"]["solver"]["success"]
    assert loose["start_numerically_feasible"] and loose["has_numerically_feasible_design"]
    assert not loose["optimization"]["solver"]["success"]
    assert [uniform.read_bytes(), benchmark.read_bytes()] == originals
    sweep.save_sweep(report, tmp_path / "sweep")
    import csv
    with (tmp_path / "sweep" / "per_start_summary.csv").open() as stream:
        assert len(list(csv.DictReader(stream))) == 50
    with (tmp_path / "sweep" / "summary.csv").open() as stream:
        assert len(list(csv.DictReader(stream))) == 5
