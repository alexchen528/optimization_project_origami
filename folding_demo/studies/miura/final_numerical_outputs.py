"""Numerical tables and compact publication plots for the final Miura review."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np


def write_csv(path, rows):
    with path.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def result_row(record):
    verified=record["verification"]
    legacy=verified["legacy"]
    evaluation=legacy["original_verification"]["original_evaluation"]
    m=evaluation["measurements"]
    f,features=m["folded"],m["flat_mesh_features"]
    dense=record["raw_dense_deployment"]
    final=legacy["original_verification"]["finalist_verification"]
    standard=(verified["standard"] or {}).get("raw") or (final or {}).get("collision_screen") or {}
    near=(verified["near"] or {}).get("raw") or legacy["near_closure"] or {}
    return dict(name=record["name"],folded_area_cm2=100*f["projected_rectangle_area"],
                folded_x_cm=10*f["projected_width"],folded_y_cm=10*f["projected_length"],
                sheet_cm2=100*m["material_area"],
                min_deployed_x_cm=dense["worst_width"]["centimeters"],
                min_deployed_y_cm=dense["worst_length"]["centimeters"],
                x_margin_cm=10*dense["worst_width"]["signed_margin"],
                y_margin_cm=10*dense["worst_length"]["signed_margin"],
                min_edge_cm=10*features["minimum_edge_length"],
                max_acute_corner_degrees=features["maximum_acute_corner_angle_degrees"],
                raw_standard_status=standard.get("status"),raw_near_status=near.get("status"),
                raw_standard_flags=len(standard.get("flagged_events",[])),raw_near_flags=len(near.get("flagged_events",[])),
                verified=verified["passed"],strict_raw=record["strict_raw"],
                strict_independent=record["strict_independent"],strictly_accepted=record["strictly_accepted"])


def analyze(report):
    baseline=report["inputs"]["miura_4x4_one_angle_window"]["x"]
    maximum=np.rad2deg(baseline[-1])
    selected=[p for p in report["sweep"] if p["name"]=="fixed_winner" and p["x"][-1] <= baseline[-1]]
    rows=[p["row"] for p in selected]
    output=dict(sweep_points=len(rows),delta_max_degrees=float(maximum),
                area_min_cm2=min(r["folded_area_cm2"] for r in rows),
                area_max_cm2=max(r["folded_area_cm2"] for r in rows),
                area_peak_to_peak_cm2=float(np.ptp([r["folded_area_cm2"] for r in rows])),
                x_peak_to_peak_cm=float(np.ptp([r["folded_x_cm"] for r in rows])),
                y_peak_to_peak_cm=float(np.ptp([r["folded_y_cm"] for r in rows])),
                max_x_formula_error_cm=max(abs(r["folded_x_cm"]-r["predicted_x_cm"]) for r in rows),
                max_y_formula_error_cm=max(abs(r["folded_y_cm"]-r["predicted_y_cm"]) for r in rows),
                uniform_counterfactual=next(r for r in rows if r["delta_radians"]==0),
                archived_one_angle=next(r for r in rows if r["delta_radians"]==baseline[-1]),
                common_extreme_support={})
    for key in ("x_min","x_max","y_min","y_max"):
        output["common_extreme_support"][key]=sorted(set.intersection(
            *(set(p["folded_extrema"][key]["supporting_vertex_ids"]) for p in selected)))
    output["nearby_cases"]={}
    for name in sorted({p["name"] for p in report["sweep"]}-{ "fixed_winner"}):
        measured=[p["row"] for p in report["sweep"] if p["name"]==name and p["x"][-1] <= baseline[-1]+1e-15]
        output["nearby_cases"][name]=dict(area_peak_to_peak_cm2=float(np.ptp([r["folded_area_cm2"] for r in measured])),
                                           x_formula_error_cm=max(abs(r["folded_x_cm"]-r["predicted_x_cm"]) for r in measured),
                                           y_formula_error_cm=max(abs(r["folded_y_cm"]-r["predicted_y_cm"]) for r in measured))
    output["precise_area_peak_to_peak_cm2"]={}
    for digits in (55,85):
        with mp.workdps(digits):
            values=[mp.mpf(next(r for r in p["endpoints"] if r["digits"]==digits)["area_cm2"])
                    for p in report["precise_endpoints"]]
            output["precise_area_peak_to_peak_cm2"][str(digits)]=mp.nstr(max(values)-min(values),digits)
    return output


def figure(report, output):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.,"axes.titlesize":8.5,
                         "axes.labelsize":8.,"xtick.labelsize":7.,"ytick.labelsize":7.,
                         "pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,
                         "axes.spines.right":False})
    rows=[p["row"] for p in report["sweep"] if p["name"]=="fixed_winner"]
    delta=np.array([r["delta_degrees"] for r in rows])
    uniform=result_row(report["verification"]["miura_4x4_uniform_window"])["folded_area_cm2"]
    optimum=np.rad2deg(report["inputs"]["miura_4x4_one_angle_window"]["x"][-1])
    blue,orange,gray="#356580","#BC8333","#59636b"
    fig,axes=plt.subplots(1,3,figsize=(7.15,2.3))
    ax=axes[0]
    ax.plot(delta,[r["folded_area_cm2"] for r in rows],color=blue,lw=1.5,label="Fixed a, b, alpha")
    ax.axhline(uniform,color=gray,lw=1,ls="--",label="Optimized uniform")
    ax.set(ylim=(0,125),ylabel=r"Enclosing area (cm$^2$)",title="(a) Folded footprint")
    ax.legend(frameon=False,fontsize=6.5,loc="lower left",handlelength=1.6)
    ax=axes[1]
    ax.plot(delta,[r["min_deployed_x_cm"] for r in rows],color=blue,lw=1.4,label="X span")
    ax.plot(delta,[r["min_deployed_y_cm"] for r in rows],color=orange,lw=1.4,label="Y span")
    ax.axhline(40,color=blue,ls=":",lw=1)
    ax.axhline(30,color=orange,ls=":",lw=1)
    ax.set(ylim=(20,47),ylabel="Minimum span (cm)",title="(b) Deployment over 85–95°")
    ax.legend(frameon=False,fontsize=6.7,loc="center left",handlelength=1.5)
    ax=axes[2]
    ax.plot(delta,[r["max_acute_corner_degrees"] for r in rows],color=blue,lw=1.4)
    ax.axhline(80,color=gray,ls=":",lw=1)
    ax.axhspan(80,83,color="#f6e9e4",zorder=0)
    ax.set(ylim=(65,83),ylabel="Largest acute corner (°)",title="(c) Panel-angle limit")
    for ax in axes:
        ax.axvline(optimum,color=gray,lw=.8,ls="--")
        ax.set(xlim=(0,12.5),xlabel=r"Boundary adjustment $\delta$ (°)",xticks=(0,5,10,12.5))
        ax.grid(axis="y",alpha=.16)
    fig.subplots_adjust(left=.075,right=.985,bottom=.22,top=.84,wspace=.42)
    for ext in ("pdf","png","svg"):
        fig.savefig(output/f"one_angle_mechanism.{ext}",dpi=300,bbox_inches="tight",pad_inches=.035)
    plt.close(fig)


def export(report, output):
    write_csv(output/"delta_sweep.csv",[p["row"] for p in report["sweep"]])
    results=[result_row(r) for r in report["verification"].values()]
    write_csv(output/"strict_comparison.csv",results)
    summary=analyze(report)
    (output/"analysis.json").write_text(json.dumps(summary,indent=2)+"\n")
    figure(report,output)
    old=summary["archived_one_angle"]
    zero=summary["uniform_counterfactual"]
    text=f"""# Final numerical review and one-angle ablation

All designs were rebuilt from full-precision archived inputs. No historical
verification cache was used. Historical archives remain unchanged.

## Fixed-parameter mechanism

Only delta changes; a, b and alpha are frozen at the archived one-angle winner.
The {summary['sweep_points']} sampled values from zero through the archived delta
give a folded-area spread of {summary['area_peak_to_peak_cm2']:.9g} cm².
The corresponding 55/85-digit endpoint spreads are
{summary['precise_area_peak_to_peak_cm2']}. These describe the tested family and
sampled interval, not a general mathematical invariance.

At delta=0 the counterfactual uses {zero['folded_area_cm2']:.9f} cm² and deploys
to minimum spans {zero['min_deployed_x_cm']:.9f} × {zero['min_deployed_y_cm']:.9f} cm.
It fails the 30 cm Y-span constraint. At the archived delta, the same frozen
triple deploys to {old['min_deployed_x_cm']:.9f} × {old['min_deployed_y_cm']:.9f} cm.
The fixed-triple delta=0 counterfactual is distinct from the independently
optimized uniform baseline, which chooses a different a, b and alpha.

The measured folded extents agree with b+4 a cos(alpha) and a sin(alpha) within
{summary['max_x_formula_error_cm']:.4g} and {summary['max_y_formula_error_cm']:.4g} cm.
The same outer support vertices persist across these sampled patterns; changing
delta moves interior panels and the deployed geometry without moving these
endpoint supports. Three nearby base triples are reported separately.

## Strict original constraints and collision verification

| Design | Endpoint cm² | Minimum edge cm | Maximum acute angle ° | Strict accepted |
|---|---:|---:|---:|---|
"""
    for r in results:
        text+=f"| {r['name']} | {r['folded_area_cm2']:.9f} | {r['min_edge_cm']:.12f} | {r['max_acute_corner_degrees']:.10f} | {r['strictly_accepted']} |\n"
    probe=report["external_review_probe"]
    text+=f"""
The external review's six ambiguous events were not assumed to reproduce. At
the three cited states this run found {probe['observed_ambiguous_checks']} raw
float64 flagged events. Full raw screens and both-precision contact probes,
including nearby activations, are preserved in review.json.gz.

Strict acceptance requires raw signed physical and bound margins >=0 on the
original path and independent path, all 401 deployment states, the 19-state
geometry protocol and both 361/522-state collision screens. The existing
historical normalized 1e-6 acceptance remains separately reported.
Confirmed crossings and unexpected contacts cannot be cleared by escalation.
Numerical ambiguity requires agreement at 55 and 85 digits and the existing
in-range ±0.05° probes. Exact-180° stacking remains allowed only at that endpoint.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.studies.miura.final_numerical_review --workers 4 --output-dir NEW_DIRECTORY
```

delta_sweep.csv uses full-precision float serialization and physical units.
review.json.gz retains exact inputs, all measurements, raw signed constraints,
actual repair evaluations, callback history and verification witnesses.
No continuous collision, finite-thickness, or global-optimality claim is made.
"""
    (output/"report.md").write_text(text,encoding="utf-8")
    (output/"reproduce.txt").write_text(
        f"conda run --no-capture-output -n origami python -m folding_demo.studies.miura.final_numerical_review --workers 4 --output-dir NEW_DIRECTORY\n")
