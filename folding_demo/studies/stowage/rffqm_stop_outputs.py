"""Write the local-angle box comparison and its precision evidence."""

import gzip
import json

import numpy as np

from folding_demo.studies.rffqm_modes.rffqm_design_space_outputs import write_csv
from .rffqm_stop_control import ALLOWANCE, leading
from .rffqm_stowage_verify import CM, HEIGHT


LABELS = {"A_saved":"A saved","A_redesigned":"A redesigned","T2_saved":"T2 saved","T2_fallback":"T2 height fallback"}
COLORS = {"A_saved":"#225e91","A_redesigned":"#398a9d","T2_saved":"#9d462a","T2_fallback":"#c08038"}


def comparison(report):
    rows = []
    selected = leading(report["designs"])
    for d in report["designs"]:
        v = d["verification"]
        dense = v["dense_deployment"]
        endpoint = v["evaluation"]["measurements"]["folded"]["projected_rectangle_area"]
        for choice,c in d["controls"].items():
            b = c["box"]
            bracket = c["bracket"]
            ext = report["leading_extensions"].get(d["mode"])
            is_leader = d["mode"] in selected and selected[d["mode"]][0]["design"]==d["design"] and selected[d["mode"]][1]==choice
            row = {"design":d["design"],"mode":d["mode"],"source":d["source_label"],"control":choice,
                   "status":"verified_fit" if c["stopping_verified"] else
                   "exceeds_height" if c["height_margin_cm"]<0 else "collision_unresolved_or_rejected",
                   "leading":is_leader,"hinges":" ".join(k["id"] for k in c["controlled_hinges"]),
                   "perimeter_vertices":" ".join(str(v) for h in c["controlled_hinges"] for v in h["perimeter_vertices"]),
                   "signed_factor":c["k"],"absolute_factor":abs(c["k"]),
                   "earliest_input_degrees":float(np.rad2deg(c["samples"][-1]["gamma_radians"])),
                   "endpoint_footprint_cm2":CM**2*endpoint,
                   "width_cm":CM*b["width"],"length_cm":CM*b["length"],"height_cm":CM*b["height"],
                   "footprint_cm2":CM**2*b["footprint"],"height_margin_cm":c["height_margin_cm"],
                   "deployed_coverage_percent":100*dense["worst_coverage"]["value"],
                   "deployed_width_cm":dense["worst_width"]["centimeters"],
                   "deployed_length_cm":dense["worst_length"]["centimeters"],
                   "mapping_error_degrees":c["mapping"]["max_residual_error_degrees"],
                   "root_error_degrees":c["mapping"]["max_root_difference_degrees"],
                   "stopping_samples":len(c["samples"]),
                   "height_cap_pass_local_degrees":bracket["passing"]["local_degrees"] if bracket else None,
                   "height_cap_fail_local_degrees":bracket["failing"]["local_degrees"] if bracket else None,
                   "extension_screen_passed":ext["passed"] if ext and is_leader else None}
            for face,e in b["extrema"].items():
                row.update({f"{face}_vertex":e["vertex"],f"{face}_panels":" ".join(map(str,e["panels"])),
                            f"{face}_input_degrees":e["gamma_degrees"],f"{face}_local_degrees":e["local_degrees"]})
            rows.append(row)
    return rows


def plot(report, path):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1,2,figsize=(10.6,4.8),layout="constrained")
    for d in report["designs"]:
        name = d["design"]
        color = COLORS[name]
        for choice,style in (("input","--"),("perimeter","-")):
            data = d["controls"][choice]
            on_grid = data["samples"]
            for ax in axes[:1]:
                ax.plot([p["local_degrees"] for p in on_grid],[p["height_cm"] for p in on_grid],
                        style,color=color,linewidth=1.6,label=LABELS[name] if choice=="perimeter" else None)
            if choice=="perimeter" and data["bracket"]:
                extended = data["bracket"]["samples"]
                axes[1].plot([p["local_degrees"] for p in extended],[p["height_cm"] for p in extended],
                             color=color,linewidth=1.65)
                edge = data["bracket"]["passing"]
                axes[1].scatter(edge["local_degrees"],edge["height_cm"],s=18,color=color,zorder=4)
    for ax in axes:
        ax.axhline(CM*HEIGHT,color="#6f6050",linestyle=":",linewidth=1)
        ax.grid(axis="y",alpha=.23)
        ax.set_xlabel("Allowed local stopping error (°)")
    axes[0].set(xlim=(0,ALLOWANCE+.05),ylim=(0,None),ylabel="Fixed box height (cm)",title="Common 3° comparison")
    axes[1].set(xlim=(0,None),ylim=(0,4.25),title="Perimeter control to 4 cm")
    axes[0].legend(frameon=False,fontsize=8,ncols=2,loc="center right")
    fig.suptitle("Fixed-box height under local hinge control",fontweight="bold")
    fig.supxlabel("Dashed lines use the original input. Solid lines use the slowest perimeter hinge.",fontsize=9)
    fig.savefig(path,dpi=220,facecolor="white")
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
    plot(report,output/"height_vs_local_tolerance.png")
