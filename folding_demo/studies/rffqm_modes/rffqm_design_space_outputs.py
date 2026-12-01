"""Write the nested design study's measurements, evidence, and same-scale figure."""

import csv
import json

import numpy as np

from folding_demo.evaluate import model_from_parameters
from folding_demo.studies.miura.material_budget_sweep import active_constraints
from folding_demo.studies.stowage.near_closure_study import CM

OUTPUT_NAMES = ("summary.csv", "per_start.csv", "verification.json", "comparison.png", "reproduce.txt")
LABELS = {"uniform": "Uniform reference", "A": "A · One adjustment",
          "B": "B · Sector split", "C": "C · Length redistribution", "D": "D · Both controls"}


def evaluation(winner):
    return winner["verification"]["original_verification"]["original_evaluation"]


def summary_row(family, winner, references, result=None):
    counts = {}
    if result:
        checks = result["checks"]
        independent_ids = {r["check_id"] for r in result["independent_ranked_checks"] if r["passed"]}
        if result["repeat_check"] and result["repeat_check"]["passed"]:
            independent_ids.add(result["repeat_check"]["check_id"])
        counts = {
            "search_evaluations": result["evaluations"], "unique_search_keys": result["unique_search_keys"],
            "geometry_failures": result["geometry_failures"],
            "ranked_verification_attempts": len(result["ranked_checks"]),
            "verified_distinct_checks": sum(c["passed"] for c in checks),
            "verified_independent_checks": len(independent_ids),
            "verified_transfers": sum(c["passed"] for c in result["transfers"]),
        }
        if winner:
            counts["starts_with_guarded_candidate_within_0p01_cm2"] = sum(
                r["best_guarded_footprint"] is not None
                and CM**2 * (r["best_guarded_footprint"] - winner["footprint"]) <= 0.01
                for r in result["starts"])
        if result["best_independent"]:
            counts["best_independent_footprint_cm2"] = CM**2 * result["best_independent"]["footprint"]
    if winner is None:
        return {"family": family, "status": "unresolved", **counts}
    check = winner["verification"]
    audit = check["original_verification"]
    fresh, dense = audit["original_evaluation"], audit["dense_deployment"]
    measurements, p = fresh["measurements"], fresh["parameters"]
    folded = measurements["folded"]
    width, length, coverage = (dense[k] for k in ("worst_width", "worst_length", "worst_coverage"))
    area, largest = folded["projected_rectangle_area"], max(measurements["flat_panel_polygon_areas"])
    tol = result["original_config"]["feasibility_tolerance"] if result else 1e-6
    return {
        "family": family, "status": "verified", "winning_source": winner["source"], **p,
        "footprint_cm2": CM**2 * area, "folded_width_cm": CM * folded["projected_width"],
        "folded_length_cm": CM * folded["projected_length"],
        "saving_vs_A_cm2": CM**2 * (references["A"] - area),
        "saving_vs_A_percent": 100 * (1 - area / references["A"]),
        "saving_vs_uniform_percent": 100 * (1 - area / references["uniform"]),
        "material_cm2": CM**2 * measurements["material_area"],
        "material_margin_cm2": CM**2 * fresh["constraint_margins"]["material_area"],
        "worst_width_cm": width["centimeters"], "worst_width_gamma_deg": width["activation_gamma_degrees"],
        "width_margin_cm": CM * width["signed_margin"], "worst_length_cm": length["centimeters"],
        "worst_length_gamma_deg": length["activation_gamma_degrees"], "length_margin_cm": CM * length["signed_margin"],
        "coverage_percent": 100 * coverage["value"], "coverage_gamma_deg": coverage["activation_gamma_degrees"],
        "largest_panel_cm2": CM**2 * largest, "footprint_to_largest_panel": area / largest,
        "active_original_limits": " | ".join(active_constraints(fresh, tol)[1]),
        "active_guarded_limits": (" | ".join(active_constraints(winner["guarded_evaluation"], tol)[1])
                                  if "guarded_evaluation" in winner else None),
        "standard_collision": check["standard_collision_status"], "near_closure_collision": check["near_closure_status"],
        **counts,
    }


def compare_figure(designs, output, *, labels=LABELS):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Rectangle

    panels = []
    for family, winner in designs:
        model = model_from_parameters(evaluation(winner)["parameters"])
        states = []
        for vertices in (model.flat_vertices, model.fold(np.pi)):
            xy = CM * vertices[:, :2]
            lo, hi = xy.min(axis=0), xy.max(axis=0)
            states.append((xy[model.faces] - (lo + hi) / 2, hi - lo))
        panels.append((family, winner, states))
    extents = np.array([[extent for _, extent in states] for _, _, states in panels])
    max_x = float(extents[..., 0].max()) + 4
    heights = extents[..., 1].max(axis=0) + [4, 6]
    columns = len(labels)
    fig, axes = plt.subplots(2, columns, figsize=(2.9 * columns, 5.2), layout="constrained",
                             gridspec_kw={"height_ratios": heights}, squeeze=False)
    fig.suptitle("4×4 crease patterns and folded packages", fontweight="bold", fontsize=17)
    for col, (family, winner, states) in enumerate(panels):
        axes[0, col].set_title(labels[family], fontsize=11, pad=5)
        for row, (polygons, (width, height)) in enumerate(states):
            ax = axes[row, col]
            at_endpoint = row == 1
            ax.add_collection(PolyCollection(polygons, facecolors=("#bad9da" if at_endpoint else "#e6eeef"),
                                            edgecolors="#263943", linewidths=0.62, alpha=0.85))
            if at_endpoint:
                ax.add_patch(Rectangle((-width / 2, -height / 2), width, height, fill=False,
                                       edgecolor="#a04329", linewidth=1.25, linestyle=(0, (3, 2))))
                ax.set_xlabel(f"{CM**2 * winner['footprint']:.2f} cm²", fontsize=10)
            ax.set(xlim=(-max_x / 2, max_x / 2), ylim=(-heights[row] / 2, heights[row] / 2),
                   xticks=[], yticks=[], aspect="equal")
            for spine in ax.spines.values():
                spine.set_visible(False)
    for col in range(len(panels), columns):
        axes[0, col].axis("off")
        axes[1, col].axis("off")
    axes[0, 0].set_ylabel("Flat · 0°", fontsize=10)
    axes[1, 0].set_ylabel("Folded · 180°", fontsize=10)
    scale_ax = axes[1, 0]
    x, y = -max_x / 2 + 2, -heights[1] / 2 + 2
    scale_ax.plot([x, x + 10], [y, y], color="#263943", linewidth=1.3)
    scale_ax.text(x + 5, y + 0.7, "10 cm", ha="center", fontsize=8)
    fig.savefig(output, dpi=240, facecolor="white")
    plt.close(fig)


def write_csv(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def save(report, output):
    output.mkdir(parents=True, exist_ok=True)
    families, references = report["families"], report["references"]
    uniforms = references["uniform"]
    designs = [("uniform", uniforms), *((r["family"], r["winner"]) for r in families)]
    winners = {family: winner for family, winner in designs if winner is not None}
    areas = {"uniform": uniforms["footprint"], "A": winners.get("A", references["A"])["footprint"]}
    rows = [summary_row("uniform", uniforms, areas),
            *(summary_row(r["family"], r["winner"], areas, r) for r in families)]
    write_csv(output / "summary.csv", rows)
    write_csv(output / "per_start.csv", [
        {"family": f["family"], "start_id": r["start_id"], **r["start"], "solver_success": r["solver"]["success"],
         "solver_message": r["solver"]["message"], **r["counts"],
         "returned_guarded_feasible": r["returned_guarded_feasible"],
         "best_guarded_footprint_cm2": (CM**2 * r["best_guarded_footprint"]
                                       if r["best_guarded_footprint"] is not None else None),
         "elapsed_seconds": r["elapsed_seconds"]}
        for f in families for r in f["starts"]])
    (output / "verification.json").write_text(json.dumps(report, allow_nan=False, separators=(",", ":")) + "\n",
                                              encoding="utf-8")
    (output / "reproduce.txt").write_text(report["command"] + "\n", encoding="utf-8")
    compare_figure(list(winners.items()), output / "comparison.png")
