"""Write tabular results and exact finalist evidence for the audit."""

import json

import numpy as np

from .final_baseline_audit import COMMAND
from folding_demo.studies.stowage.near_closure_study import CM, write_csv


def screen_counts(screen):
    if not screen:
        return {"confirmed_events": None, "unexpected_contacts": None, "inconclusive_checks": None}
    primary = screen.get("counts_by_event_type", {})
    nearby = screen.get("nearby_rechecks", {}).get("pair_counts_by_event_type", {})

    def count(*keys):
        return sum(s.get(k, 0) for s in (primary, nearby) for k in keys)

    return {"confirmed_events": count("interior_crossing", "coplanar_overlap"),
            "unexpected_contacts": count("unexpected_edge_contact", "unexpected_point_contact"),
            "inconclusive_checks": (count("inconclusive") + len(screen.get("fold_or_geometry_failures", []))
                                    + len(screen.get("nearby_rechecks", {}).get("fold_failures", []))
                                    + int("states_requested" not in screen))}


def summary_rows(report):
    rows = []
    for u, n in zip(report["results"][::2], report["results"][1::2]):
        before = 100 * (1 - n["references"][0]["prior_footprint_cm2"] / u["references"][0]["prior_footprint_cm2"])
        after = 100 * (1 - n["winner"]["footprint"] / u["winner"]["footprint"]) if u["winner"] and n["winner"] else None
        for family in (u, n):
            prior = family["references"][0]
            prior_check = next(c for c in family["checks"] if c["check_id"] == prior["check_id"])
            w = family["winner"] or {}
            check = w.get("verification", {})
            original = check.get("original_verification") or {}
            original_eval = original.get("original_evaluation") or {}
            finalist = original.get("finalist_verification") or {}
            p = original_eval.get("parameters") or {}
            m = original_eval.get("measurements") or {}
            margins = original_eval.get("constraint_margins") or {}
            dense = original.get("dense_deployment") or {}
            width = dense.get("worst_width") or {}
            length = dense.get("worst_length") or {}
            alternative = family["alternative_uniform_winner"]
            rows.append({
                "case": family["name"], "family": family["family"], "cap_cm2": family["cap_cm2"],
                "window_half_width_deg": family["window_half_width_deg"], "delta_limit_deg": family["delta_limit_deg"],
                "prior_source_path": prior["path"], "prior_footprint_cm2": prior["prior_footprint_cm2"],
                "prior_passed_audit": prior["passed"], "prior_rejection_stage": prior_check["rejection_stage"],
                "prior_standard_status": prior_check["standard_collision_status"],
                "prior_dense_status": prior_check["near_closure_status"],
                "audited_footprint_cm2": CM**2 * w["footprint"] if w else None,
                "sheet_cm2": CM**2 * m["material_area"] if m else None,
                "a": p.get("a"), "b": p.get("b"), "alpha_rad": p.get("alpha_radians"),
                "alpha_deg": p.get("alpha_degrees"), "delta_rad": p.get("delta_radians", 0.) if p else None,
                "delta_deg": p.get("delta_degrees", 0.) if p else None,
                "width_margin_cm": CM * width["signed_margin"] if width else None,
                "length_margin_cm": CM * length["signed_margin"] if length else None,
                "material_margin_cm2": CM**2 * margins["material_area"] if margins else None,
                "worst_width_gamma_deg": width.get("activation_gamma_degrees"),
                "worst_length_gamma_deg": length.get("activation_gamma_degrees"),
                "minimum_edge_lower_margin_cm": CM * min(v for k, v in margins.items() if "_edge_" in k and k.endswith("_lower")) if margins else None,
                "minimum_corner_upper_margin_deg": np.rad2deg(min(v for k, v in margins.items() if "_corner_" in k and k.endswith("_upper"))) if margins else None,
                "winning_source": w.get("source"), "winning_start_id": w.get("start_id"),
                "active_guarded_constraints": " | ".join(w.get("active_guarded_constraints", ())),
                "verification_status": "verified" if w else "unresolved",
                "standard_collision_status": check.get("standard_collision_status"),
                "dense_collision_status": check.get("near_closure_status"),
                **{f"standard_{k}": v for k, v in screen_counts(finalist.get("collision_screen")).items()},
                **{f"dense_{k}": v for k, v in screen_counts(check.get("near_closure")).items()},
                "prior_savings_percent": before, "audited_savings_percent": after,
                "savings_change_percentage_points": after - before if after is not None else None,
                "slsqp_starts": len(family["runs"]), "local_geometry_evaluations": family["new_local_evaluations"],
                "unique_local_parameter_keys": family["unique_local_parameter_keys"],
                "ranked_rejections_before_winner": sum(not c["passed"] for c in family["ranked_checks"]),
                "alternative_uniform_verified_footprint_cm2": CM**2 * alternative["footprint"] if alternative else None,
            })
    return rows


def start_rows(report):
    rows = []
    for family in report["results"]:
        for r in family["runs"]:
            a, b, alpha, *delta = r["start"]["x"]
            p = r["returned_parameters"] or {}
            counts = r["counts"]
            rows.append({
                "case": family["name"], "family": family["family"], "start_id": r["start_id"],
                "source": r["start"]["source"], "sobol_index": r["start"].get("sobol_index"),
                "a": a, "b": b, "alpha_rad": alpha, "delta_rad": delta[0] if delta else 0.,
                "initial_guarded_feasible": r["initial_guarded_feasible"], "solver_success": r["solver"]["success"],
                "solver_status": r["solver"]["status"], "solver_message": r["solver"]["message"],
                "returned_a": p.get("a"), "returned_b": p.get("b"), "returned_alpha_rad": p.get("alpha_radians"),
                "returned_delta_rad": p.get("delta_radians", 0.) if p else None,
                "returned_guarded_feasible": r["returned_guarded_feasible"],
                "returned_footprint_cm2": CM**2 * r["returned_footprint"] if r["returned_footprint"] is not None else None,
                "best_guarded_footprint_cm2": CM**2 * r["best_guarded_footprint"] if r["best_guarded_footprint"] is not None else None,
                "geometry_evaluations": counts["distinct_design_evaluations"], "geometry_failures": counts["geometry_failures"],
                "cache_hits": counts["cache_hits"], "elapsed_seconds": r["elapsed_seconds"],
            })
    return rows


def save(report, output):
    output.mkdir(parents=True, exist_ok=True)
    report["summary"] = summary_rows(report)
    (output / "verification.json").write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    write_csv(output / "summary.csv", report["summary"])
    write_csv(output / "per_start.csv", start_rows(report))
    (output / "reproduce.txt").write_text(COMMAND + "\n")
