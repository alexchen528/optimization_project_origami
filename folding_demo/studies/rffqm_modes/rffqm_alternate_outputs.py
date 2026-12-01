"""Write alternate-mode witnesses, blocking evidence and geometry budgets."""

import gzip
import json

from .rffqm_design_space_outputs import write_csv
from .rffqm_layout_transfer_inputs import measurements
from .rffqm_mode_coverage import coverage, footprint


def witness_columns(record, name):
    if record is None:
        return {f"{name}_witness":None, f"{name}_footprint_cm2":None, f"{name}_coverage_percent":None}
    m = measurements(record["verification"])
    return {f"{name}_witness":record["label"], f"{name}_footprint_cm2":m["footprint_cm2"],
            f"{name}_coverage_percent":100*m["coverage"],f"{name}_sheet_cm2":m["sheet_cm2"],
            f"{name}_width_cm":m["width_cm"],f"{name}_length_cm":m["length_cm"],
            f"{name}_coverage_activation_degrees":m["gamma_degrees"]}


def per_mode(archive):
    rows = []
    for name, records in archive["verified"].items():
        stages = [s for s in archive["stages"] if s["mode"]==name]
        first = next((s for s in stages if s.get("first_block")),None)
        event = first["first_block_event"] if first else None
        rounds = [r for s in stages for r in s["rounds"]]
        rows.append({"mode":name,
                     "status":"verified" if records else "unresolved",
                     "ordinary_evaluations":sum(r["actual_evaluations"] for r in rounds if not r["targets"]),
                     "repair_evaluations":sum(r["actual_evaluations"] for r in rounds if r["targets"]),
                     "confirmation_evaluations":sum(r["actual_evaluations"] for r in archive["confirmation"]
                                                    if r["mode"]==name),
                     "verified_designs":len(records),
                     "independent_verified_designs":sum(r["design"].get("independent",False) for r in records),
                     "first_unresolved_stage": (first["floor"] or "span_only") if first else None,
                     "first_blocking_check":first["first_block"] if first else None,
                     "first_crossing_pair":str(event["panel_ids"]) if event else None,
                     "first_crossing_activation_degrees":event["gamma_degrees"] if event else None,
                     **witness_columns(max(records,key=coverage,default=None),"highest"),
                     **{k:v for floor in (.45,.50)
                        for k,v in witness_columns(
                            min((r for r in records if coverage(r)>=floor),key=footprint,default=None),
                            f"floor_{round(100*floor)}").items()}})
    return rows


def per_stage(archive):
    rows = []
    confirmation = [{"mode":r["mode"],"floor":r["floor"],"status":"matched_confirmation","rounds":[r]}
                    for r in archive["confirmation"]]
    for s in archive["stages"]+confirmation:
        for r in s["rounds"] or [None]:
            target = r and r["targets"]
            rows.append({"mode":s["mode"],"coverage_floor_percent":100*s["floor"] if s["floor"] else None,
                         "stage_status":s["status"],"round":r["label"] if r else None,
                         "evaluation_budget":r["budget"] if r else 0,
                         "geometry_evaluations":r["actual_evaluations"] if r else 0,
                         "active_pair_states":len(target) if target else 0,
                         "starts":len(r["runs"]) if r else 0,
                         "guarded_evaluations":sum(x["counts"]["numerically_feasible"] for x in r["runs"]) if r else 0,
                         "finalists":len(r["finalists"]) if r else 0,
                         "verified":sum(v["verification"]["passed"] for v in r["finalists"]) if r else 0,
                         "first_blocking_check":s.get("first_block")})
    return rows


def save(archive,output):
    output.mkdir(parents=True,exist_ok=True)
    temp = output/"verification.partial.json.gz"
    with gzip.open(temp,"wt",encoding="utf-8",compresslevel=4) as f:
        json.dump(archive,f,allow_nan=False,separators=(",",":"))
        f.write("\n")
    temp.replace(output/"verification.json.gz")
    write_csv(output/"per_mode.csv",per_mode(archive))
    write_csv(output/"per_stage.csv",per_stage(archive))
    (output/"reproduce.txt").write_text(archive["command"]+"\n",encoding="utf-8")
