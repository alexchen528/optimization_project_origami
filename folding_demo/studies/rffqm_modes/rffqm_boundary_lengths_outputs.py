"""Export evidence from the independent-boundary-length study."""

import json

import numpy as np

from folding_demo.evaluate import model_from_parameters
from folding_demo.studies.miura.material_budget_sweep import active_constraints
from folding_demo.studies.stowage.near_closure_study import CM
from .rffqm_design_space_outputs import compare_figure, evaluation, summary_row, write_csv

OUTPUT_NAMES = ("summary.csv", "per_start.csv", "verification.json", "comparison.png", "reproduce.txt")
LABELS = {"D": "D · Redistributed bottom", "E": "E · Independent bottom", "F": "F · Independent sides"}


def side_deviations(model):
    return [max(abs(np.asarray(side) / np.mean(side) - 1))
            for side in (model.left_lengths, model.bottom_lengths)]


def measurements(family, winner, references):
    row = summary_row(family, winner, references)
    if winner is None:
        return row
    del row["saving_vs_A_cm2"], row["saving_vs_A_percent"]
    area = winner["footprint"]
    row["change_vs_D_cm2"] = CM**2 * (area - references["A"])
    row["change_vs_D_percent"] = 100 * (area / references["A"] - 1)
    fresh = evaluation(winner)
    model = model_from_parameters(fresh["parameters"])
    for side, lengths in (("left", model.left_lengths), ("bottom", model.bottom_lengths)):
        row.update({f"{side}_{i}_cm": CM * value for i, value in enumerate(lengths)})
    left, bottom = side_deviations(model)
    row.update(max_left_mean_deviation_percent=100 * left, max_bottom_mean_deviation_percent=100 * bottom)
    active, _ = active_constraints(fresh, 1e-6)
    row["active_panel_incidence_ids"] = " | ".join(name for name in active if name.startswith("panel_"))
    return row


def save(report, output):
    output.mkdir(parents=True, exist_ok=True)
    control, families = report["control"], report["families"]
    refs = {"A": control["footprint"], "uniform": report["source_uniform_footprint_cm2"] / CM**2}
    designs = [("D", control), *((f["family"], f["winner"]) for f in families)]
    rows = [measurements("D", control, refs)]
    for family in families:
        name, winner, recovery = (family[k] for k in ("family", "winner", "independent_recovery"))
        transfer_ids = {t["check_id"] for t in family["transfers"]}
        independent = [c for c in family["checks"] if c["check_id"] not in transfer_ids]
        rows.append(measurements(name, winner, refs) | {
            "ordinary_or_targeted_starts": len(family["starts"]),
            "solver_successful_starts": sum(r["solver"]["success"] for r in family["starts"]),
            "search_evaluations": family["evaluations"], "unique_search_keys": family["unique_search_keys"],
            "geometry_failures": family["geometry_failures"],
            "ranked_verification_attempts": len(family["ranked_checks"]),
            "verified_independent_candidates": sum(c["passed"] for c in independent),
            "independent_verification_attempts": len(independent),
            "verified_independent_recovery_cm2": CM**2 * recovery["footprint"] if recovery else None,
            "verification_seconds": family["verification_seconds"],
        })
    write_csv(output / "summary.csv", rows)
    write_csv(output / "per_start.csv", [
        {"family": f["family"], "start_id": r["start_id"],
         "start_kind": (report["start_kinds"][r["start_id"] - 1] if "_" not in f["family"]
                        else ("projected_winner" if r["start_id"] == 1 else "near_D")),
         **r["start"], "solver_success": r["solver"]["success"], "solver_message": r["solver"]["message"],
         **r["counts"], "returned_guarded_feasible": r["returned_guarded_feasible"],
         "best_guarded_footprint_cm2": (CM**2 * r["best_guarded_footprint"]
                                       if r["best_guarded_footprint"] is not None else None),
         "elapsed_seconds": r["elapsed_seconds"]}
        for f in families for r in f["starts"]])
    (output / "verification.json").write_text(json.dumps(report, allow_nan=False, separators=(",", ":")) + "\n",
                                              encoding="utf-8")
    (output / "reproduce.txt").write_text(report["command"] + "\n", encoding="utf-8")
    compare_figure([(f, w) for f, w in designs if f in LABELS and w], output / "comparison.png", labels=LABELS)
