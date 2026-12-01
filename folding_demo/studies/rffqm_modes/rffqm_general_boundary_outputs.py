"""Export sign coverage, verification evidence, and the same-scale comparison."""

from collections import Counter
import json

from folding_demo.studies.stowage.near_closure_study import CM
from .rffqm_design_space_outputs import compare_figure, summary_row, write_csv

OUTPUT_NAMES = ("sign_coverage.csv", "summary.csv", "per_mode.csv", "verification.json", "comparison.png", "reproduce.txt")


def sign_string(signs):
    return "".join("+" if sign == 1 else "-" for sign in signs)


def save_pilot(pilot, output):
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "sign_coverage.csv", [
        {**row, "boundary_signs": sign_string(row["boundary_signs"]),
         "marched_interior_modes": " | ".join(map(sign_string, row["marched_interior_modes"])),
         "measured_rotation_patterns": " | ".join(map(sign_string, row["measured_rotation_patterns"])),
         "failures": json.dumps(row["failures"], sort_keys=True)}
        for row in pilot["assignments"]])


def mode_row(result):
    config = result["original_config"]
    independent_checks = {c["check_id"] for c in result["checks"]} - {r["check_id"] for r in result["transfers"]}
    reason_counts = Counter(c["rejection_stage"] for c in result["checks"] if not c["passed"])
    winner = result["winner"]
    return {"search": result["family"], "boundary_signs": sign_string(config["boundary_signs"]),
            "interior_signs": sign_string(config["interior_signs"]),
            "rotation_signs": sign_string(config["rotation_signs"]), "starts": len(result["starts"]),
            "evaluation_budget_per_start": result["evaluation_budget_per_start"],
            "evaluations": result["evaluations"], "unique_keys": result["unique_search_keys"],
            "geometry_failures": result["geometry_failures"],
            "guarded_candidates": result["guarded_candidate_count"],
            "best_guarded_cm2": (CM**2 * result["smallest_guarded_footprint"]
                                 if result["smallest_guarded_footprint"] is not None else None),
            "finalists_shortlisted": result["finalist_shortlist_size"],
            "independent_candidates_checked": len(independent_checks),
            "independent_candidates_verified": sum(c["passed"] for c in result["checks"]
                                                   if c["check_id"] in independent_checks),
            "verified_footprint_cm2": CM**2 * winner["footprint"] if winner else None,
            "winning_source": winner["source"] if winner else None,
            "independent_recovery_cm2": (CM**2 * result["independent_recovery"]["footprint"]
                                         if result["independent_recovery"] else None),
            "rejections_by_stage": json.dumps(reason_counts, sort_keys=True)}


def save(report, output):
    controls = report["controls"]
    searches = report["searches"]
    a = searches[0]["winner"]
    different = min((r for r in searches[1:] if r["winner"]), key=lambda r: r["winner"]["footprint"], default=None)
    b = different["winner"] if different else None
    report["best_different_mode_search"] = different["family"] if different else None
    refs = {"A": controls["G"]["footprint"], "uniform": controls["uniform"]["footprint"]}
    designs = [("G", controls["G"]), ("A", a), ("B", b)]
    rows = [summary_row(f, w, refs) for f, w in designs]
    for row, (family, winner) in zip(rows, designs, strict=True):
        if winner:
            verification = winner["verification"]["original_verification"]
            m = verification["original_evaluation"]["measurements"]
            row["interior_signs"] = sign_string(m["interior_signs"])
            row["signed_rotation_pattern"] = sign_string(m["rotation_signs"])
            row["absolute_change_vs_G_cm2"] = CM**2 * (winner["footprint"]-refs["A"])
            del row["saving_vs_A_cm2"], row["saving_vs_A_percent"]
    write_csv(output / "summary.csv", rows)
    write_csv(output / "per_mode.csv", [mode_row(r) for r in searches])
    with (output / "verification.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    (output / "reproduce.txt").write_text(report["command"] + "\n", encoding="utf-8")
    labels = {"G": "G · Saved control", "A": "A · Historical mode", "B": "B · Different mode"}
    visible = [(f, w) for f, w in designs if w]
    compare_figure(visible, output / "comparison.png", labels={f: labels[f] for f, _ in visible})
