"""Tables and geometric figures for the RFFQM coverage-floor study."""

import gzip
import json

import numpy as np

from folding_demo.evaluate import model_from_parameters
from folding_demo.studies.stowage.near_closure_study import CM
from folding_demo.projected_coverage import coverage_geometry
from .rffqm_design_space_outputs import write_csv
from .rffqm_general_boundary_outputs import sign_string
from folding_demo.rffqm_precision import PRECISIONS, PreciseMesh, float_vertices


OUTPUT_NAMES = ("summary.csv", "verification.json.gz", "footprint_vs_coverage.png", "deployed_50_overlay.png", "reproduce.txt")
COLORS = {"A": "#326795", "B2": "#b05232", "P1": "#3c7858", "P2": "#79519a", "P3": "#83691a", "P4": "#367982"}
LABELS = {"A": "Historical mode", "B2": "Alternate mode B2", **{f"P{i}": f"Pilot mode {i}" for i in range(1, 5)}}


def summary(report):
    rows = []
    for c in sorted(report["cells"], key=lambda c: (c["mode"], c["floor"])):
        row = {"mode": c["mode"], "coverage_floor_percent": 100*c["floor"],
               "status": "verified" if c["winner"] else "unresolved",
               "winner": c["winner"], "verified_candidates": len(c["eligible_verified_labels"]),
               "starts": sum(len(r["starts"]) for r in c["rounds"]),
               "search_evaluations": sum(s["counts"]["distinct_design_evaluations"]
                                         for r in c["rounds"] for s in r["runs"]),
               "geometry_failures": sum(s["counts"]["geometry_failures"] for r in c["rounds"] for s in r["runs"]),
               "refinements": len(c["rounds"])-1}
        points = [r["numerical_best"]["footprint"] for r in c["rounds"] if r["numerical_best"]]
        row["best_guarded_cm2"] = CM**2*min(points) if points else None
        if c["winner"]:
            p = next(r for r in report["verified_by_mode"][c["mode"]] if r["label"] == c["winner"])
            v = p["verification"]
            m = v["evaluation"]["measurements"]
            folded = m["folded"]
            dense = v["dense_deployment"]
            worst = dense["worst_coverage"]
            row.update(footprint_cm2=CM**2*folded["projected_rectangle_area"],
                       folded_x_cm=CM*folded["projected_width"], folded_y_cm=CM*folded["projected_length"],
                       material_cm2=CM**2*m["material_area"], worst_coverage_percent=100*worst["value"],
                       coverage_margin_pp=100*(worst["value"]-c["floor"]),
                       worst_coverage_gamma_degrees=worst["activation_gamma_degrees"],
                       worst_width_cm=dense["worst_width"]["centimeters"], worst_length_cm=dense["worst_length"]["centimeters"],
                       boundary_signs=sign_string(p["design"]["boundary_signs"]))
        rows.append(row)
    return rows


def plot_tradeoff(rows, path):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8.6, 5.0), layout="constrained")
    fig.suptitle("Folded footprint versus deployed coverage", fontweight="bold")
    ax.grid(axis="y", alpha=.23)
    floor_values = sorted({r["coverage_floor_percent"] for r in rows})
    modes = [m for m in COLORS if any(r["mode"] == m for r in rows)]
    for i,m in enumerate(modes):
        points = [r for r in rows if r["mode"] == m]
        passing = {r["coverage_floor_percent"]: r["footprint_cm2"] for r in points if r["status"] == "verified"}
        if passing:
            ax.plot(floor_values, [passing.get(x, np.nan) for x in floor_values], marker="o", linewidth=2,
                    color=COLORS[m], label=LABELS[m])
        missing = [r["coverage_floor_percent"] for r in points if r["status"] == "unresolved"]
        if missing:
            shift = .17*(i-(len(modes)-1)/2)
            ax.scatter([x+shift for x in missing], [-.045]*len(missing), transform=ax.get_xaxis_transform(),
                       marker="x", color=COLORS[m], clip_on=False, label=LABELS[m] if not passing else None)
    if any(r["status"] == "unresolved" for r in rows):
        ax.text(.01, -.045, "× Unresolved", ha="left", va="center", transform=ax.transAxes, fontsize=9)
    ax.set(xlabel="Required worst sampled coverage (%)", ylabel="Verified folded footprint (cm²)",
           xticks=floor_values, xlim=(min(floor_values)-1.3, max(floor_values)+1.3))
    ax.tick_params(axis="x", pad=25)
    ax.legend(frameon=False, ncols=2, fontsize=9)
    fig.savefig(path, dpi=220)
    plt.close(fig)


def plot_deployed(record, mode, path):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Patch, Rectangle

    v = record["verification"]
    model = model_from_parameters(v["evaluation"]["parameters"])
    dense = v["dense_deployment"]
    worst = dense["worst_coverage"]
    angle = worst["activation_gamma_radians"]
    vertices = (float_vertices(PreciseMesh(record["design"]["x"], model, PRECISIONS[-1]).fold(angle)[0])
                if v.get("precision_evaluation") is not None else model.fold(angle))
    bounds = np.array(dense["coverage_target_bounds"])
    fraction, tiles = coverage_geometry(vertices, model.faces, bounds, pieces=True)
    np.testing.assert_allclose(fraction, worst["value"], atol=1e-10, rtol=0)
    covered, gap, crease = "#367f88", "#eee2cb", "#263b46"
    fig, ax = plt.subplots(figsize=(8.1, 5.6), layout="constrained")
    fig.suptitle("Best verified design at the 50% coverage floor", fontweight="bold")
    ax.set_title(f"{LABELS[mode]} · {100*fraction:.3f}% coverage at γ = {np.rad2deg(angle):.3f}°", fontsize=11)
    width, length = CM*np.ptp(bounds, axis=0)
    ax.add_patch(Rectangle(CM*bounds[0], width, length, facecolor=gap, edgecolor="none"))
    ax.add_collection(PolyCollection([CM*p for p in tiles], facecolors=covered, edgecolors="none", antialiaseds=False))
    ax.add_collection(PolyCollection(CM*vertices[model.faces, :2], facecolors="none", edgecolors=crease, linewidths=.75))
    ax.add_patch(Rectangle(CM*bounds[0], width, length, facecolor="none", edgecolor="#805b36", linestyle="--", linewidth=1.5))
    xy = CM*np.vstack((vertices[:, :2], bounds))
    ax.set(xlim=(xy[:, 0].min()-1.2, xy[:, 0].max()+1.2),
           ylim=(xy[:, 1].min()-1.2, xy[:, 1].max()+1.2),
           xlabel="Anchor X (cm)", ylabel="Anchor Y (cm)", aspect="equal")
    ax.legend(handles=[Patch(color=covered, label="Covered target"), Patch(color=gap, label="Target gap"),
                       Patch(facecolor="none", edgecolor=crease, label="Panel outlines")],
              loc="upper center", bbox_to_anchor=(.5, -.11), ncols=3, frameon=False)
    fig.savefig(path, dpi=240)
    plt.close(fig)


def save(report, output):
    output.mkdir(parents=True, exist_ok=True)
    rows = summary(report)
    write_csv(output/"summary.csv", rows)
    (output/"reproduce.txt").write_text(report["command"]+"\n", encoding="utf-8")
    with gzip.open(output/"verification.json.gz", "wt", encoding="utf-8", compresslevel=4) as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    plot_tradeoff(rows, output/"footprint_vs_coverage.png")
    candidates = [r for r in rows if r["coverage_floor_percent"] == 50. and r["status"] == "verified"]
    if candidates:
        b = min(candidates, key=lambda r: r["footprint_cm2"])
        record = next(r for r in report["verified_by_mode"][b["mode"]] if r["label"] == b["winner"])
        plot_deployed(record, b["mode"], output/"deployed_50_overlay.png")
