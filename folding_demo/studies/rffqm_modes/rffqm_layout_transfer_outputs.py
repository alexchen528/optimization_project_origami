"""Write separately archived evidence and a common-scale footprint comparison."""

import gzip
import json

from folding_demo.studies.stowage.near_closure_study import CM
from .rffqm_design_space_outputs import write_csv
from .rffqm_layout_transfer_inputs import measurements, verification_outcome
from .rffqm_mode_coverage import footprint

COLORS = {"A":"#2d618a", "B2":"#ac4e34", "T1":"#ac4e34", "T2":"#397554", "T3":"#765297"}


def screen_status(verification, near=False):
    return verification_outcome(verification)["near" if near else "standard"]


def independently_verified(case):
    ids = {a["id"] for a in case["attempts"] if a["kind"]=="independent_sobol"}
    by_start = {}
    for record in case["checks"]:
        if record["verification"]["passed"]:
            for origin in record["design"]["sobol_origins"]:
                start_id = origin["start_id"]
                if start_id in ids:
                    by_start[start_id] = min(by_start.get(start_id,float("inf")),footprint(record))
    return by_start


def summary(report):
    rows = []
    for c in report["cells"]:
        records=report["verified_by_mode"][f"4x{c['columns']}_{c['mode']}"]
        independent = independently_verified(c)
        refinement_evaluations = sum(r["run"]["counts"]["distinct_design_evaluations"] for r in c["refinements"])
        winner = next((r for r in records if r["label"]==c["winner"]),None)
        best = c["best_guarded"]
        row = {"layout":f"4x{c['columns']}", "mode":c["mode"], "coverage_floor_percent":100*c["floor"],
               "status":"verified" if winner else "unresolved", "winner":c["winner"],
               "search_evaluations":c["search_evaluations"], "cross_start_unique_evaluations":c["cross_start_unique_evaluations"],
               "search_starts":len(c["runs"]), "attempted_starts":len(c["attempts"]),
               "refinement_evaluations":refinement_evaluations, "best_guarded_cm2":CM**2*best["footprint"] if best else None,
               "verified_independent_starts":len(independent), "independent_best_cm2":min(independent.values(),default=None),
               "independent_largest_cm2":max(independent.values(),default=None)}
        if winner:
            v=winner["verification"]
            m=measurements(v)
            folded=v["evaluation"]["measurements"]["folded"]
            cap_margin=v["evaluation"]["constraint_margins"]["material_area"]
            d=winner["design"]
            row.update(footprint_cm2=m["footprint_cm2"], folded_x_cm=CM*folded["projected_width"],
                       folded_y_cm=CM*folded["projected_length"], material_cm2=m["sheet_cm2"],
                       material_margin_cm2=CM**2*cap_margin, worst_width_cm=m["width_cm"],
                       width_margin_cm=m["width_cm"]-40, worst_length_cm=m["length_cm"],
                       length_margin_cm=m["length_cm"]-30, worst_coverage_percent=100*m["coverage"],
                       coverage_margin_pp=100*(m["coverage"]-c["floor"]), worst_coverage_gamma_degrees=m["gamma_degrees"],
                       boundary_signs="".join("+" if s>0 else "-" for s in d["boundary_signs"]),
                       interior_signs="".join("+" if s>0 else "-" for s in d["interior_signs"]),
                       rotation_signs="".join("+" if s>0 else "-" for s in d["rotation_signs"]),
                       standard_screen=screen_status(v), near_screen=screen_status(v,near=True))
        rows.append(row)
    return rows


def fallback_rows(report):
    rows=[]
    for case in report["max_coverage_fallback"]:
        records=report["verified_by_mode"][f"4x6_{case['mode']}"]
        witness = next((r for r in records if r["label"]==case["best_verified"]),None)
        rows.append({"layout":"4x6", "mode":case["mode"],
                     "status":"verified" if witness else "unresolved", "best_verified":case["best_verified"],
                     "starts":len(case["runs"]), "search_evaluations":sum(r["geometry_evaluations_new"] for r in case["runs"]),
                     **(measurements(witness["verification"]) if witness else {})})
    return rows


def plot(rows, report, path):
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(1,2,sharey=True,figsize=(9.4,4.5),layout="constrained")
    for ax, layout in zip(axes,("4x4","4x6"),strict=True):
        subset=[r for r in rows if r["layout"]==layout]
        modes=list(dict.fromkeys(r["mode"] for r in subset))
        for i,mode in enumerate(modes):
            x = np.array([45.,50.])+(.32*(i-(len(modes)-1)/2))
            y = [next(r.get("footprint_cm2",np.nan) for r in subset
                      if r["mode"]==mode and r["coverage_floor_percent"]==floor) for floor in (45.,50.)]
            passing=np.isfinite(y)
            label = "Historical mode" if mode=="A" else mode
            if any(passing):
                ax.plot(x,y,color=COLORS[mode],label=label,linewidth=1.9,marker="o")
            if not all(passing):
                ax.scatter(x[~passing],[-.035]*sum(~passing),transform=ax.get_xaxis_transform(),
                           marker="x",color=COLORS[mode],s=42,linewidths=1.6,zorder=4,
                           clip_on=False,label=label if not any(passing) else None)
        if layout=="4x4":
            for mode in ("A","B2"):
                records = report["replays"]
                ax.plot([45,50],[footprint(records[f"saved_{mode}_45"]),footprint(records[f"saved_{mode}_50"])],
                        "--",linewidth=1,color=COLORS[mode],alpha=.45)
        ax.set(title=layout.replace("x"," × ")+" panels",xlabel="Required worst sampled coverage (%)",
               xticks=[45,50],xlim=(43,52))
        ax.tick_params(axis="x",pad=18)
        ax.grid(axis="y",alpha=.24)
        ax.legend(frameon=False,ncols=2,loc="upper left",fontsize=8)
    axes[0].set_ylabel("Verified folded footprint (cm²)")
    fig.suptitle("Folding modes across panel layouts",fontweight="bold")
    fig.supxlabel("× Unresolved   ·   Dashed lines show the saved 4 × 4 results",fontsize=9)
    fig.savefig(path,dpi=240,facecolor="white")
    plt.close(fig)


def save(report, output):
    output.mkdir(parents=True,exist_ok=True)
    with gzip.open(output/"verification.json.gz","wt",encoding="utf-8",compresslevel=4) as stream:
        json.dump(report,stream,allow_nan=False,separators=(",",":"))
        stream.write("\n")
    rows=summary(report)
    write_csv(output/"summary.csv",rows)
    fallback=fallback_rows(report)
    if fallback:
        write_csv(output/"max_coverage.csv",fallback)
    (output/"reproduce.txt").write_text(report["command"]+"\n",encoding="utf-8")
    plot(rows,report,output/"comparison.png")
