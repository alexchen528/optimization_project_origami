"""Distinct-attempt accounting, reproducible sampling, and common acceptance."""

from dataclasses import replace

import numpy as np
import pytest

import folding_demo.studies.miura.benchmark as benchmark
from folding_demo.config import NonuniformMiuraConfig
from folding_demo.evaluate import parameters_dict, parameters_vector
from folding_demo.optimize import optimize_design

CONFIG = NonuniformMiuraConfig()


def test_invalid_infeasible_and_duplicate_draw_budget_accounting(monkeypatch):
    import folding_demo.optimize as optimize

    proposals = iter([CONFIG.initial, (1.8, 1.1, 1.0, 0.01),
                      (1.9, 1.1, 1.0, 0.01), (0.8, 1.4, 1.0, 0.01)])

    class FixedRng:
        def uniform(self, low, high):
            return np.array(next(proposals), dtype=np.float64)

    def evaluate(x, config):
        valid, feasible = x[0] != 1.8, x[0] not in (1.8, 1.9)
        return {"parameters": parameters_dict(x), "geometry_valid": valid,
                "numerically_feasible": feasible, "failure_reason": None if valid else "Synthetic failure",
                "measurements": {"folded": {"projected_rectangle_area": x[0] * x[1]},
                                 "material_area": 12.0} if valid else None,
                "max_normalized_violation": 0.0 if feasible else 1.0 if valid else None}

    monkeypatch.setattr(benchmark.np.random, "default_rng", lambda seed: FixedRng())
    monkeypatch.setattr(optimize, "evaluate_design", evaluate)
    run = benchmark.random_search(CONFIG, 4, 0)
    counts, trace = run["search"]["counts"], run["search"]["trace"]
    assert counts["distinct_design_evaluations"] == 4
    assert counts["requests"] == 5 and counts["cache_hits"] == 1
    assert counts["geometry_failures"] == 1
    assert counts["valid_but_infeasible"] == 1 and counts["numerically_feasible"] == 2
    assert run["search"]["random_draws"] == 4 and run["search"]["duplicate_draws"] == 1
    assert [e["evaluation_index"] for e in trace] == [1, 2, 3, 4]
    assert trace[1]["failure_reason"] == "Synthetic failure"
    assert not trace[2]["numerically_feasible"]
    assert trace[1]["best_numerically_feasible_area"] == trace[0]["folded_footprint"]


def test_seeded_random_search_repeatability_and_box_sampling():
    a = benchmark.random_search(CONFIG, 12, 7)
    b = benchmark.random_search(CONFIG, 12, 7)
    c = benchmark.random_search(CONFIG, 12, 8)
    trace = a["search"]["trace"]
    assert trace == b["search"]["trace"]
    assert trace != c["search"]["trace"]
    assert parameters_vector(trace[0]["parameters"]) == CONFIG.initial
    low, high = np.asarray(CONFIG.bounds).T
    expected = np.random.default_rng(7).uniform(low, high)
    np.testing.assert_array_equal(parameters_vector(trace[1]["parameters"]), expected)
    points = np.array([parameters_vector(e["parameters"]) for e in trace])
    assert np.all(points >= low) and np.all(points <= high)
    assert len(set(map(tuple, points))) == 12
    assert a["search"]["counts"]["distinct_design_evaluations"] == 12


def test_one_attempt_budget_contains_only_shared_start():
    run = benchmark.random_search(CONFIG, 1, 11)
    assert run["search"]["random_draws"] == 0
    assert parameters_vector(run["search"]["trace"][0]["parameters"]) == CONFIG.initial
    with pytest.raises(ValueError, match="Budget"):
        benchmark.random_search(CONFIG, 0, 11)


def test_slsqp_trace_counts_search_probes_without_final_verification():
    report = optimize_design(replace(CONFIG, maxiter=1))
    trace, counts = report["evaluation_trace"], report["search_evaluation_counts"]
    assert len(trace) == counts["distinct_design_evaluations"]
    assert len(trace) == report["evaluation_counts"]["unique_design_evaluations"]
    assert len(trace) == len({parameters_vector(r["parameters"]) for r in trace})
    assert len(trace) > len(report["history"])
    assert counts["geometry_failures"] + counts["valid_but_infeasible"] + counts["numerically_feasible"] == len(trace)
    assert counts["numerically_feasible"] == len(report["feasible_archive"])
    assert report["evaluation_counts"]["independent_selected_evaluations"] == 1
    assert report["search_elapsed_seconds"] > 0 and report["verification_elapsed_seconds"] > 0


def test_unseen_solver_return_is_separate_verification_not_free_budget(monkeypatch):
    import folding_demo.optimize as module
    from scipy.optimize import OptimizeResult

    def solver(fun, x0, **kwargs):
        fun(x0)
        # Deliberately return a point not previously passed to the evaluator.
        return OptimizeResult(x=x0 + [0, 0, 0, 0.001], success=False, status=9,
                              message="Synthetic return", nit=1, nfev=1, njev=0, fun=1.0)

    monkeypatch.setattr(module, "minimize", solver)
    r = optimize_design(CONFIG)
    assert r["search_evaluation_counts"]["distinct_design_evaluations"] == 1
    assert len(r["evaluation_trace"]) == len(r["feasible_archive"]) == 1
    assert r["evaluation_counts"]["independent_solver_return_evaluations"] == 1
    assert r["evaluation_counts"]["independent_selected_evaluations"] == 1


def candidate(index, a, area, feasible=True):
    return {"evaluation_index": index, "parameters": parameters_dict((a, 1.0, 1.0, 0.0)),
            "folded_footprint": area, "numerically_feasible": feasible}


def test_ranked_verification_skips_failures_and_stops_at_first_pass(monkeypatch):
    trace = [candidate(1, 1.2, 3), candidate(2, 1.1, 1), candidate(3, 1.3, 2), candidate(4, 1.4, 0.5, False)]
    seen = []

    def verify(x, config):
        seen.append(x[0])
        passed = x[0] == 1.3
        return {"passed": passed, "reason": None if passed else "Rejected by screen",
                "evaluation": {"parameters": parameters_dict(x), "geometry_valid": True,
                               "max_normalized_violation": 0,
                               "measurements": {"folded": {"projected_rectangle_area": 2}, "material_area": 12}},
                "path_validation": {"passed": True},
                "collision_screen": {"status": "no_flagged_events_at_sampled_states" if passed else "collision_detected"}}

    monkeypatch.setattr(benchmark, "verify_candidate", verify)
    result = benchmark.select_screened_candidate(trace, CONFIG)
    assert seen == [1.1, 1.3]
    assert result["selected_candidate"]["search_evaluation_index"] == 3
    assert result["selected_candidate"]["rank"] == 2
    assert result["counts"]["fresh_design_evaluations"] == 2
    monkeypatch.setattr(benchmark, "verify_candidate", lambda x, config: {
        "passed": False, "path_validation": None, "collision_screen": None})
    failed = benchmark.select_screened_candidate(trace, CONFIG)
    assert failed["selected_candidate"] is None and failed["status"] == "no_passing_candidate"
    assert failed["counts"]["fresh_design_evaluations"] == 3


def clean_screen():
    return {"status": "no_flagged_events_at_sampled_states", "states_requested": 361,
            "states_pair_checks_complete": 361, "states_successfully_checked_conclusively": 361,
            "total_pair_checks": 43320, "has_inconclusive_checks": False,
            "has_confirmed_collision": False, "has_unexpected_contact": False, "states": []}


def test_common_acceptance_rejects_ambiguous_or_incomplete_screens(monkeypatch):
    screen = clean_screen()
    monkeypatch.setattr(benchmark, "screen_model", lambda model: dict(screen))
    assert benchmark.verify_candidate(CONFIG.initial, CONFIG)["passed"]
    screen["has_inconclusive_checks"] = True
    assert not benchmark.verify_candidate(CONFIG.initial, CONFIG)["passed"]
    screen["has_inconclusive_checks"] = False
    screen["states_pair_checks_complete"] = 360
    assert not benchmark.verify_candidate(CONFIG.initial, CONFIG)["passed"]
    result = benchmark.verify_candidate((-1, 1, 1, 0), CONFIG)
    assert not result["passed"] and result["collision_screen"] is None


def test_failed_path_attempt_is_counted(monkeypatch):
    from folding_demo.geometry import GeometryError

    def invalid_path(model):
        raise GeometryError("Synthetic path failure")

    monkeypatch.setattr(benchmark, "validate_demo", invalid_path)
    trace = [candidate(1, 1, 2.6)]
    result = benchmark.select_screened_candidate(trace, CONFIG)
    assert result["selected_candidate"] is None
    assert result["counts"]["path_validations"] == 1
    assert result["counts"]["collision_screens"] == 0
    assert "Synthetic path failure" in result["candidate_checks"][0]["reason"]


def test_summary_counts_missing_trials_and_relative_threshold():
    baseline = {"evaluation": {"measurements": {"folded": {"projected_rectangle_area": 1.1}}}}
    slsqp = {"verification": {"selected_candidate": {"folded_footprint": 1.0}}}
    random_trials = [{"seed": seed, "verification": {"selected_candidate":
                     {"folded_footprint": area} if area is not None else None}}
                     for seed, area in enumerate((1.001, 1.002, None))]
    summary = benchmark.summarize_results(baseline, slsqp, random_trials)
    assert summary["random_trials_with_passing_candidate"] == 2
    assert summary["random_trials_without_passing_candidate"] == [2]
    assert summary["random_trials_improving_uniform"] == 2
    assert summary["random_trials_within_0_1_percent_of_slsqp_or_better"] == 1
    assert summary["random_screened_median_among_passing_trials"] == pytest.approx(1.0015)


def test_export_refuses_to_overwrite_source_report(tmp_path):
    source = tmp_path / "report.json"
    source.write_text("original")
    with pytest.raises(ValueError, match="overwrite"):
        benchmark.save_benchmark({"source_reports": [{"path": str(source)}]}, tmp_path)
    assert source.read_text() == "original"
