"""Audit-specific pairing, dense grid, and strict verification regressions."""

import numpy as np

from folding_demo.studies.miura.benchmark import collision_screen_passed
from folding_demo.studies.miura.final_baseline_audit import (
    ALTERNATIVE, CAP, CASES, NEAR_DEGREES, REVIEW_DEGREES, SOBOL_COUNT,
    family_config, family_starts, rank_candidates,
)


def test_sobol_and_alternative_are_paired_before_saved_starts():
    u = family_starts("uniform", {"source": "prior", "x": (.5, 1.6, 1.0)})
    n = family_starts("nonuniform", {"source": "prior", "x": (.6, 1.5, 1.1, .04)})
    assert len(u) == len(n) == SOBOL_COUNT + 2
    assert len({s["x"] for s in u[:SOBOL_COUNT]}) == 64
    for left, right in zip(u[:-1], n[:-1]):
        assert left["source"] == right["source"]
        assert right["x"] == (*left["x"], 0.)
    assert u[-2]["x"] == ALTERNATIVE
    assert n[-1]["x"][-1] == .04


def test_configuration_keeps_original_width_length_caps_and_bounds():
    for name, cap, window, delta in CASES:
        assert cap == (16 if name == "nominal_loose" else CAP)
        for f in ("uniform", "nonuniform"):
            original, guard = family_config(cap, window, delta, f)
            assert original.min_width == 4 and original.min_length == 3
            assert original.max_material_area == cap
            assert guard.min_width > original.min_width and guard.min_length > original.min_length
            assert guard.max_material_area < original.max_material_area
            assert original.bounds == guard.bounds and original.enforce_panel_limits
            assert len(original.deployment_gammas) == (5 if window else 1)
            if f == "nonuniform":
                assert original.bounds[-1] == (-np.deg2rad(delta), np.deg2rad(delta))


def test_dense_grid_includes_reported_state_and_checks_flags_independently():
    assert NEAR_DEGREES[0] == 179.5 and NEAR_DEGREES[-1] == 180
    assert REVIEW_DEGREES in NEAR_DEGREES
    assert np.diff(NEAR_DEGREES).max() <= .001 + 3e-14
    n = len(NEAR_DEGREES)
    clean = {"status": "no_flagged_events_at_sampled_states", "states_requested": n,
             "states_pair_checks_complete": n, "states_successfully_checked_conclusively": n,
             "total_pair_checks": n * 120, "has_inconclusive_checks": False,
             "has_confirmed_collision": False, "has_unexpected_contact": False}
    assert not collision_screen_passed(clean)
    assert collision_screen_passed(clean, expected_states=n)
    for flag in ("has_inconclusive_checks", "has_confirmed_collision", "has_unexpected_contact"):
        assert not collision_screen_passed(clean | {flag: True}, expected_states=n)


def test_ranked_search_continues_after_near_closure_rejection():
    pool = {(2.,): {"source": "accepted", "footprint": 1.2},
            (1.,): {"source": "rejected", "footprint": 1.1},
            (3.,): {"source": "unchecked", "footprint": 1.3}}

    def verify(x):
        assert x != (3.,)
        return {"check_id": int(x[0]), "passed": x == (2.,),
                "rejection_stage": "near_closure_collision_screen" if x == (1.,) else None}

    winner, attempts = rank_candidates(pool, verify)
    assert [a["passed"] for a in attempts] == [False, True]
    assert attempts[0]["rejection_stage"] == "near_closure_collision_screen"
    assert winner["source"] == "accepted" and winner["rank"] == 2
