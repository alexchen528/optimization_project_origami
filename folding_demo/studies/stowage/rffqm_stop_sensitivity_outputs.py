"""Report verified stopping sensitivity and limiting box faces."""

import gzip
import json

from folding_demo.studies.rffqm_modes.rffqm_design_space_outputs import write_csv
from .rffqm_stop_outputs import COLORS, LABELS
from .rffqm_stop_sensitivity import EPSILONS
from .rffqm_stowage_verify import CM, HEIGHT


def comparison(report):
    rows = []
    for name,design in report["designs"].items():
        v = design["base_verification"]
        coverage = v["dense_deployment"]["worst_coverage"]["value"]
        tested = design["collision_verification"]
        bracket = design["epsilon_height_bracket"] or ()
        for e in design["boxes"]:
            eps,b = e["epsilon_degrees"],e["box"]
            status = tested["passed"] or tested["prefixes"].get(eps,tested["prefixes"].get(str(eps),{})).get("passed",False)
            kinds = []
            if eps in EPSILONS:
                kinds.append("requested")
            if eps in bracket:
                kinds.append("height_pass_bound" if eps==bracket[0] else "height_fail_bound")
            if eps in (report["crossing"]["xy_crossover"] or ()):
                kinds.append("xy_crossover")
            if eps in (report["crossing"]["joint_fit_crossover"] or ()):
                kinds.append("joint_fit_crossover")
            row = {"design":name,"mode":design["mode"],"epsilon_degrees":eps,
                   "kind":" ".join(kinds),"control_hinges":" ".join(design["hinges"]),
                   "nominal_input_shortfall_degrees":design["nominal_input_shortfall_degrees"],
                   "earliest_engine_degrees":e["earliest_engine_degrees"],"sample_count":e["sample_count"],
                   "width_cm":CM*b["width"],"length_cm":CM*b["length"],"height_cm":CM*b["height"],
                   "footprint_cm2":CM**2*b["footprint"],"height_margin_cm":CM*(HEIGHT-b["height"]),
                   "fits_height":b["height"]<=HEIGHT,"passed_collision":status,
                   "worst_coverage_percent":100*coverage}
            for face,p in b["extrema"].items():
                row.update({f"{face}_cm":CM*p["value"],f"{face}_input_degrees":p["gamma_degrees"],
                            f"{face}_vertex":p["vertex"],f"{face}_panels":" ".join(map(str,p["panels"])),
                            f"{face}_precision_error_cm":p["coordinate_check_error_cm"]})
            rows.append(row)
    return rows


def plot(report,path):
    import matplotlib.pyplot as plt

    fig,axes = plt.subplots(1,2,figsize=(10.8,4.8),layout="constrained")
    for name,design in report["designs"].items():
        rows = [p for p in design["curve"] if p["epsilon_degrees"]<=max(EPSILONS)]
        for ax,key in zip(axes,("height_cm","footprint_cm2"),strict=True):
            ax.plot([p["epsilon_degrees"] for p in rows],[p[key] for p in rows],
                    color=COLORS[name],linestyle="--" if name.endswith("saved") else "-",
                    linewidth=1.65,label=LABELS[name])
    cap = report["designs"]["T2_fallback"]["epsilon_height_bracket"]
    crossover = report["crossing"]["xy_crossover"]
    axes[0].axhline(CM*HEIGHT,color="#665944",linestyle=":",label="4 cm limit")
    if cap:
        axes[0].axvline(sum(cap)/2,color="#86663e",linestyle=":",alpha=.72)
    if crossover:
        axes[1].axvline(sum(crossover)/2,color="#665944",linestyle=":",label="XY crossover")
    for ax,label in zip(axes,("Fixed box height (cm)","Fixed XY footprint (cm²)"),strict=True):
        ax.set_xscale("symlog",linthresh=.001)
        ax.set(xlim=(0,.101),xlabel="Extra input shortfall ε (°)",ylabel=label)
        ax.set_xticks([0,.001,.003,.006,.01,.1],["0",".001",".003",".006",".01",".1"])
        ax.grid(axis="y",alpha=.23)
        ax.legend(frameon=False,fontsize=8,ncols=2)
    fig.suptitle("Stopping sensitivity at a fixed 3° local tolerance",fontweight="bold")
    fig.savefig(path,dpi=220,facecolor="white")
    plt.close(fig)


def save(report,output):
    output.mkdir(parents=True,exist_ok=True)
    temp = output/"verification.partial.json.gz"
    with gzip.open(temp,"wt",encoding="utf-8",compresslevel=4) as f:
        json.dump(report,f,allow_nan=False,separators=(",",":"))
        f.write("\n")
    temp.replace(output/"verification.json.gz")
    write_csv(output/"results.csv",comparison(report))
    (output/"reproduce.txt").write_text(report["command"]+"\n",encoding="utf-8")
    plot(report,output/"box_vs_extra_shortfall.png")
