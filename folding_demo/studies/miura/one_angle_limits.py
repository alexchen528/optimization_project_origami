"""Bracket the sampled physical limits along the fixed-triple delta ablation.

python -m folding_demo.studies.miura.one_angle_limits --output-dir NEW
Only the indicated scalar margins are bracketed; no continuous-path or
whole-interval collision clearance is inferred from these threshold probes.
"""

import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np

from folding_demo.deployment import check_deployment_window
from folding_demo.optimize import EvaluationCache
from folding_demo.studies.consolidation.registry import load_registry, resolve
from .final_numerical_review import save


def run(output):
    output.mkdir(parents=True,exist_ok=False)
    entry=next(e for e in load_registry()["designs"] if e["id"]=="miura_4x4_one_angle_window")
    design=resolve(entry)
    config=replace(design["original"],coverage_target=None)
    base=design["x"]
    cache=EvaluationCache(config)

    def margin(delta,kind):
        e=cache((*base[:-1],float(delta)))
        if not e["geometry_valid"]:
            raise ValueError(e["failure_reason"])
        m=e["measurements"]
        f=m["flat_mesh_features"]
        return dict(length=min(r["projected_length"] for r in m["deployment_samples"])-config.min_length,
                    corner=config.max_corner_angle-np.deg2rad(f["maximum_acute_corner_angle_degrees"]),
                    edge=f["minimum_edge_length"]-config.min_panel_edge,
                    material=config.max_material_area-m["material_area"])[kind]

    result=dict(source=entry["source"],base_x=base,bounds_degrees=[0.,15.],brackets={},
                units=dict(length="model length; multiply by 10 for cm",corner="radians",
                           edge="model length; multiply by 10 for cm",material="model area; multiply by 100 for cm²"),
                scope="Scalar-margin brackets on the sampled deployment grid; only the separately verified repair has full collision clearance",
                implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    for kind in ("length","corner","edge","material"):
        low,high=0.,float(np.deg2rad(15.))
        first=margin(low,kind)
        if first*margin(high,kind)>=0:
            result["brackets"][kind]=None
            continue
        while high-low>1e-12:
            mid=(low+high)/2
            if first*margin(mid,kind)>0:
                low=mid
            else:
                high=mid
        result["brackets"][kind]=dict(delta_radians=[low,high],delta_degrees=list(map(float,np.rad2deg([low,high]))),
                                       signed_margins=[margin(low,kind),margin(high,kind)],
                                       endpoint_deployment=[check_deployment_window((*base[:-1],g),config,5.) for g in (low,high)])
    save(output/"full_precision.json.gz",dict(summary=result,evaluations=[dict(x=list(k),evaluation=e) for k,e in cache.cache.items()]))
    summary={**result,"brackets":{k:None if v is None else {key:value for key,value in v.items() if key!="endpoint_deployment"}
                                  for k,v in result["brackets"].items()},"evaluation_counts":cache.counts()}
    (output/"limits.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary["brackets"],indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,required=True)
    run(parser.parse_args().output_dir)
