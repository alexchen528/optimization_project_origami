"""Comparison, full-precision evidence and sampled stowage curves."""

import gzip
import json

import numpy as np

from folding_demo.studies.rffqm_modes.rffqm_design_space_outputs import write_csv
from .rffqm_stowage_verify import CM, HEIGHT_LIMIT, SOLVE_ANGLES


def winners(report):
    records = {}
    for name, control in report["controls"].items():
        verified = report["verified"][name]
        low = report["fallback_verified"].get(name,[])
        if verified:
            final = min(verified,key=lambda r:r["dense_box"]["footprint"])
            records[name] = (control,"redesign",final)
        else:
            final = min(low,key=lambda r:r["dense_box"]["height"],default=None)
            records[name] = (control,"height_fallback",final)
    return records


def result_row(mode, kind, r, counts):
    result = {"mode":mode,"kind":kind,"status":
              "unresolved" if r is None else "fits" if r["height_margin_cm"]>=0 else "exceeds_height",
              **counts}
    if r is None:
        return result
    b = r["dense_box"]
    v = r["verification"]
    evaluation = v["evaluation"]
    dense = v["dense_deployment"]
    signed = evaluation["constraint_margins"]
    result.update(label=r["label"], start_kind=r["design"].get("start_kind"),
                  endpoint_footprint_cm2=CM**2*evaluation["measurements"]["folded"]["projected_rectangle_area"],
                  box_width_cm=CM*b["width"], box_length_cm=CM*b["length"], box_height_cm=CM*b["height"],
                  box_footprint_cm2=CM**2*b["footprint"], height_margin_cm=r["height_margin_cm"],
                  minimum_deployed_width_cm=dense["worst_width"]["centimeters"],
                  minimum_deployed_length_cm=dense["worst_length"]["centimeters"],
                  width_margin_cm=CM*dense["worst_width"]["signed_margin"],
                  length_margin_cm=CM*dense["worst_length"]["signed_margin"],
                  worst_coverage_percent=100*dense["worst_coverage"]["value"],
                  coverage_margin_pp=100*dense["worst_coverage"]["signed_margin"],
                  sheet_cm2=CM**2*evaluation["measurements"]["material_area"],
                  material_margin_cm2=CM**2* signed["material_area"],
                  min_edge_margin_cm=CM*min(value for key,value in signed.items() if "_edge_" in key),
                  min_corner_margin_degrees=float(np.rad2deg(min(value for key,value in signed.items() if "_corner_" in key))),
                  independent_start=r["design"].get("independent",False))
    for s in b["states"]:
        if round(s["gamma_degrees"],8) in SOLVE_ANGLES:
            for key in ("width","length","height"):
                result[f"at_{round(s['gamma_degrees'])}_{key}_cm"] = CM*s[key]
    for name,p in b["extrema"].items():
        result.update({f"{name}_cm":CM*p["value"], f"{name}_gamma_degrees":p["gamma_degrees"],
                       f"{name}_vertex":p["vertex"], f"{name}_panels":" ".join(map(str,p["panels"]))})
    return result


def comparison(report):
    rows = []
    for name,(control,kind,winner) in winners(report).items():
        rounds = report["rounds"][name]
        fallback = report["fallback_rounds"].get(name,[])
        counts = {"matched_evaluations":sum(r["actual_evaluations"] for r in rounds),
                  "matched_repair_evaluations":sum(r["actual_evaluations"] for r in rounds if r["targets"]),
                  "fallback_evaluations":sum(r["actual_evaluations"] for r in fallback),
                  "fallback_repair_evaluations":sum(r["actual_evaluations"] for r in fallback if r["targets"])}
        rows.extend([result_row(name,"saved",control,{}),result_row(name,kind,winner,counts)])
    return rows


def plot(report, path):
    import matplotlib.pyplot as plt

    colors = {"A":"#23648a","T2":"#a34b32"}
    fig,axes = plt.subplots(3,1,sharex=True,figsize=(8,8),layout="constrained")
    for mode,(control,kind,winner) in winners(report).items():
        for r,suffix,linestyle in ((control,"saved","--"),(winner,"lowest height" if kind=="height_fallback" else "redesigned","-")):
            if r is None:
                continue
            box = r["dense_box"]
            states = box["states"]
            gamma = [s["gamma_degrees"] for s in states]
            for ax, dimension in zip(axes,("width","length","height"),strict=True):
                ax.plot(gamma,[CM*s[dimension] for s in states],color=colors[mode],
                        linestyle=linestyle,linewidth=1.6,label=f"{mode} {suffix}")
                ax.scatter([180.055], [CM*box[dimension]],marker="s",s=19,color=colors[mode],
                           facecolors="white" if suffix=="saved" else colors[mode],zorder=3)
    for ax, label in zip(axes,("X width (cm)","Y length (cm)","Z height (cm)"),strict=True):
        ax.set_ylabel(label)
        ax.axvline(180,color="#888888",linewidth=.7,alpha=.6)
        ax.grid(axis="y",alpha=.2)
    axes[0].legend(loc="best",frameon=False,ncols=2,fontsize=9)
    axes[-1].axhline(HEIGHT_LIMIT,color="#776934",linewidth=1,linestyle=":",label="4 cm cap")
    axes[-1].legend(handles=axes[-1].get_legend_handles_labels()[0][-1:],loc="upper center",frameon=False)
    axes[-1].set(xlabel="Activation (°)",xticks=[177,178,179,180],xlim=(176.97,180.12))
    fig.suptitle("Stowage dimensions by sampled stop",fontweight="bold")
    fig.supxlabel("Lines show dimensions at each stop. Squares show the fixed box for the whole window.",fontsize=9)
    fig.savefig(path,dpi=200,facecolor="white")
    plt.close(fig)


def save(report,output):
    output.mkdir(parents=True,exist_ok=True)
    temp = output/"verification.partial.json.gz"
    with gzip.open(temp,"wt",encoding="utf-8",compresslevel=4) as f:
        json.dump(report,f,allow_nan=False,separators=(",",":"))
        f.write("\n")
    temp.replace(output/"verification.json.gz")
    write_csv(output/"comparison.csv",comparison(report))
    (output/"reproduce.txt").write_text(report["command"]+"\n",encoding="utf-8")
    plot(report,output/"stowage_dimensions.png")
