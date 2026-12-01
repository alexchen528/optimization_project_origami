"""Plot and export the bounded boundary-angle search evidence."""

import json

import numpy as np

from folding_demo.config import BOTTOM_OFFSETS, LEFT_OFFSETS
from folding_demo.evaluate import model_from_parameters
from folding_demo.geometry import TOLERANCE
from folding_demo.studies.miura.material_budget_sweep import active_constraints
from folding_demo.studies.stowage.near_closure_study import CM
from .rffqm_design_space_outputs import compare_figure, evaluation, summary_row, write_csv

OUTPUT_NAMES = ("summary.csv", "per_start.csv", "verification.json", "comparison.png", "reproduce.txt")
LABELS = {"F": "F · Control", "E": "E · Material witness",
          "G": "G · Bottom angles", "H": "H · Bottom and left angles"}


def rectangle_vertices(model):
    xy = model.fold(np.pi)[:, :2]
    tol = TOLERANCE * np.ptp(xy, axis=0).max()
    edges = {}
    for axis, name in enumerate(("x", "y")):
        for side, bound in (("min", xy[:, axis].min()), ("max", xy[:, axis].max())):
            vertices = np.flatnonzero(np.abs(xy[:, axis] - bound) <= tol)
            edges[f"{name}_{side}"] = [list(divmod(int(i), model.panel_columns + 1)) for i in vertices]
    return edges


def physical_details(winner):
    fresh = evaluation(winner)
    p = fresh["parameters"]
    offsets = {name: p.get(f"{name}_radians", 0.) for name in (*BOTTOM_OFFSETS, *LEFT_OFFSETS)}
    if "delta_radians" in p:
        delta, split = p["delta_radians"], p["s_radians"]
        offsets[BOTTOM_OFFSETS[2]], offsets[BOTTOM_OFFSETS[3]] = delta + split, delta - split
    model = model_from_parameters(p)
    active, _ = active_constraints(fresh, 1e-6)
    return {"offsets_radians": offsets, "rectangle_edges": rectangle_vertices(model),
            "boundary_lengths_cm": {"left": [CM * v for v in model.left_lengths],
                                    "bottom": [CM * v for v in model.bottom_lengths]},
            "active_panel_incidence_ids": [name for name in active if name.startswith("panel_")]}


def format_row(family, winner, areas, details, reference_edges):
    row = summary_row(family, winner, areas)
    if winner is None:
        return row
    del row["saving_vs_A_cm2"], row["saving_vs_A_percent"]
    row["change_vs_F_cm2"] = CM**2 * (winner["footprint"] - areas["A"])
    for name, value in details["offsets_radians"].items():
        row[f"{name}_degrees"] = float(np.rad2deg(value))
    for edge, vertices in details["rectangle_edges"].items():
        row[f"folded_{edge}_vertices"] = " | ".join(f"({r},{c})" for r, c in vertices)
    row["rectangle_vertices_changed_vs_F"] = details["rectangle_edges"] != reference_edges
    row["active_panel_incidence_ids"] = " | ".join(details["active_panel_incidence_ids"])
    return row


def verified_material_candidates(report):
    """Retain sheet/coverage observations whose verified areas are near F's."""
    baseline = report["references"]["F"]["footprint"]
    window = report["recovery_window_cm2"] / CM**2
    records = []
    for f in report["families"]:
        transfers = {t["check_id"] for t in f["transfers"]}
        for c in f["checks"]:
            if not c["passed"]:
                continue
            v = c["original_verification"]
            fresh = v["original_evaluation"]
            m = fresh["measurements"]
            area = m["folded"]["projected_rectangle_area"]
            if abs(area - baseline) <= window:
                records.append({"family": f["family"], "check_id": c["check_id"],
                                "transfer": c["check_id"] in transfers, "parameters": fresh["parameters"],
                                "footprint_cm2": CM**2 * area, "material_cm2": CM**2 * m["material_area"],
                                "coverage_percent": 100 * v["dense_deployment"]["worst_coverage"]["value"]})
    return sorted(records, key=lambda r: r["material_cm2"])


def save(report, output):
    output.mkdir(parents=True, exist_ok=True)
    refs, families = report["references"], report["families"]
    designs = [("F", refs["F"]), ("E", refs["E"]), *((f["family"], f["winner"]) for f in families)]
    detail = {name: physical_details(w) for name, w in designs if w}
    report["design_details"] = detail
    report["verified_material_candidates_near_F"] = verified_material_candidates(report)
    areas = {"A": refs["F"]["footprint"], "uniform": report["source"]["uniform_footprint_cm2"] / CM**2}
    rows = [format_row(f, w, areas, detail.get(f), detail["F"]["rectangle_edges"]) for f, w in designs]
    for row, family in zip(rows[2:], families, strict=True):
        transfer_ids = {t["check_id"] for t in family["transfers"]}
        independent = [c for c in family["checks"] if c["check_id"] not in transfer_ids]
        recovery = family["independent_recovery"]
        row.update(starts=len(family["starts"]), search_evaluations=family["evaluations"],
                   unique_search_keys=family["unique_search_keys"], geometry_failures=family["geometry_failures"],
                   solver_successful_starts=sum(r["solver"]["success"] for r in family["starts"]),
                   verified_independent_candidates=sum(c["passed"] for c in independent),
                   independent_verification_attempts=len(independent),
                   ranked_verification_attempts=len(family["ranked_checks"]),
                   independent_recovery_cm2=CM**2 * recovery["footprint"] if recovery else None)
    write_csv(output / "summary.csv", rows)
    prep = {r["start_id"]: r for r in report["start_preparation"]}
    write_csv(output / "per_start.csv", [
        {"family": f["family"], "start_id": r["start_id"], "start_kind": prep[r["start_id"]]["kind"],
         "retained_fraction": prep[r["start_id"]]["attempts"][-1]["fraction"],
         "retry_count": len(prep[r["start_id"]]["attempts"]) - 1,
         "raw_geometry_valid": prep[r["start_id"]]["attempts"][0]["compatibility"][f["family"]]["geometry_valid"],
         **r["start"], "solver_success": r["solver"]["success"], "solver_message": r["solver"]["message"],
         **r["counts"], "returned_guarded_feasible": r["returned_guarded_feasible"],
         "best_guarded_footprint_cm2": (CM**2 * r["best_guarded_footprint"]
                                       if r["best_guarded_footprint"] is not None else None),
         "elapsed_seconds": r["elapsed_seconds"]}
        for f in families for r in f["starts"]])
    with (output / "verification.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    (output / "reproduce.txt").write_text(report["command"] + "\n", encoding="utf-8")
    compare_figure([(f, w) for f, w in designs if w], output / "comparison.png", labels=LABELS)
