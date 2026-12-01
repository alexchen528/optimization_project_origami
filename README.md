# RFFQM origami package optimization

The project starts with uniform Miura and a one-angle adjustment, then
compares general-boundary RFFQM designs and signed folding modes on 4×4 and
4×6 meshes. It measures the endpoint footprint in the fixed last-panel
frame, with limits on deployed spans, coverage and sheet area. The 4×4
baseline audit verified a **15.14% footprint saving** from one adjustable
angle. Later studies compare modes at matched search effort and measure
fixed stowage boxes across engine-input and local hinge stopping intervals.
Collision findings apply to sampled, ideal zero-thickness folding states.
[Course report evidence index](docs/Course-Report-Evidence.md)

## Start here

Use a full Git checkout and run the commands from its root. Some studies
compare their inputs byte-for-byte against earlier Git revisions.
[Environment](environment.yml) · [Pinned Python packages](requirements.txt)

```sh
conda env create -f environment.yml
conda run -n origami python -m pip check
conda run -n origami python -m pytest -q
```

The documented environment uses Python 3.12.16. An existing `origami`
environment can be checked against the pins before running the studies.

## Main results

| Study | Saved evidence |
|---|---|
| [Final 4×4 baseline audit](docs/Final-Baseline-Audit.md) | [Audited pairs](outputs/final_baseline_audit/summary.csv) · [Verification](outputs/final_baseline_audit/verification.json) · [Starts](outputs/final_baseline_audit/per_start.csv) |
| [4×4 RFFQM design-space study](docs/RFFQM-Design-Space.md) | [Designs](outputs/rffqm_design_space/summary.csv) · [Verification](outputs/rffqm_design_space/verification.json) · [Flat and folded comparison](outputs/rffqm_design_space/comparison.png) |
| [4×4 independent boundary lengths](docs/RFFQM-Boundary-Lengths.md) | [Designs](outputs/rffqm_boundary_lengths/summary.csv) · [Verification](outputs/rffqm_boundary_lengths/verification.json) · [Flat and folded comparison](outputs/rffqm_boundary_lengths/comparison.png) |
| [4×4 boundary-angle freedom](docs/RFFQM-Boundary-Angles.md) | [Designs](outputs/rffqm_boundary_angles/summary.csv) · [Verification](outputs/rffqm_boundary_angles/verification.json) · [Flat and folded comparison](outputs/rffqm_boundary_angles/comparison.png) |
| [4×4 general boundary angles and folding modes](docs/RFFQM-General-Boundary.md) | [Sign coverage](outputs/rffqm_general_boundary/sign_coverage.csv) · [Verified designs](outputs/rffqm_general_boundary/summary.csv) · [Verification](outputs/rffqm_general_boundary/verification.json) |
| [Precision follow-up for boundary modes](docs/RFFQM-Boundary-Followup.md) | [Per-mode results](outputs/rffqm_boundary_followup/per_mode.csv) · [Full-precision evidence](outputs/rffqm_boundary_followup/verification.json) |
| [4×4 folding modes at coverage floors](docs/RFFQM-Mode-Coverage.md) | [Mode-by-coverage results](outputs/rffqm_mode_coverage/summary.csv) · [Footprint plot](outputs/rffqm_mode_coverage/footprint_vs_coverage.png) · [Full-precision evidence](outputs/rffqm_mode_coverage/verification.json.gz) |
| [4×6 folding-mode coverage transfer](docs/RFFQM-Layout-Transfer.md) | [Layout-by-mode results](outputs/rffqm_layout_transfer/summary.csv) · [Footprint plot](outputs/rffqm_layout_transfer/comparison.png) · [Full-precision evidence](outputs/rffqm_layout_transfer/verification.json.gz) |
| [4×6 alternate-mode feasibility and repair](docs/RFFQM-Alternate-Feasibility.md) | [Per-mode results](outputs/rffqm_alternate_followup/per_mode.csv) · [Per-stage effort](outputs/rffqm_alternate_followup/per_stage.csv) · [Verification and rejection evidence](outputs/rffqm_alternate_followup/verification.json.gz) |
| [4×6 fixed stowage boxes for A and T2](docs/RFFQM-Stowage-Study.md) | [Comparison](outputs/rffqm_stowage_study/comparison.csv) · [Stowage dimensions](outputs/rffqm_stowage_study/stowage_dimensions.png) · [Verification](outputs/rffqm_stowage_study/verification.json.gz) |
| [4×6 local hinge stopping control](docs/RFFQM-Local-Stop-Control.md) | [Comparison](outputs/rffqm_stop_control/comparison.csv) · [Height plot](outputs/rffqm_stop_control/height_vs_local_tolerance.png) · [Verification](outputs/rffqm_stop_control/verification.json.gz) |
| [Final stopping-tolerance audit](docs/RFFQM-Final-Stop-Audit.md) | [Sensitivity results](outputs/rffqm_stop_sensitivity/results.csv) · [Height and footprint plot](outputs/rffqm_stop_sensitivity/box_vs_extra_shortfall.png) · [Verification](outputs/rffqm_stop_sensitivity/verification.json.gz) |
| [Minimum material for 38% coverage](docs/Material-Threshold-Study.md) | [Designs](outputs/material_threshold_study/designs.csv) · [Verification](outputs/material_threshold_study/report.json) · [Mechanism figure](outputs/material_threshold_study/mechanism.png) |
| [4×6 enclosure redesign](docs/Enclosure-Redesign-Study.md) | [Before and after](outputs/enclosure_redesign_study/summary.csv) · [Verification](outputs/enclosure_redesign_study/verification.json) · [Height curves](outputs/enclosure_redesign_study/height_vs_activation.png) |
| [Crease control under a 3° allowance](docs/Crease-Control-Study.md) | [Comparisons](outputs/crease_control_study/summary.csv) · [Verification](outputs/crease_control_study/report.json) · [Height curves](outputs/crease_control_study/height_vs_local_shortfall.png) |

The following commands use fresh output directories for the reproduced
results. Full searches can take several minutes. Use a headless plotting
backend for runs without a display.

```sh
run_dir=$(mktemp -d)
export MPLBACKEND=Agg
export MPLCONFIGDIR="$run_dir/matplotlib"

conda run --no-capture-output -n origami python -m folding_demo --output-dir "$run_dir/demo"
conda run -n origami python -m folding_demo.checks

conda run --no-capture-output -n origami python -m folding_demo.final_baseline_audit --workers 3 --output-dir "$run_dir/baseline"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_design_space --workers 4 --output-dir "$run_dir/rffqm"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_lengths --workers 6 --output-dir "$run_dir/rffqm_lengths"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_angles --workers 6 --output-dir "$run_dir/rffqm_angles"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_general_boundary --workers 6 --output-dir "$run_dir/rffqm_general"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_followup --workers 6 --evaluations-per-start 2200 --output-dir "$run_dir/rffqm_followup"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_mode_coverage --workers 6 --primary-budget 1600 --extra-budget 1200 --output-dir "$run_dir/rffqm_coverage"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_layout_transfer --workers 8 --evaluations 8000 --max-attempts 64 --output-dir "$run_dir/rffqm_layout_transfer"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_alternate_followup --workers 8 --evaluations 3600 --repair-evaluations 2400 --output-dir "$run_dir/rffqm_alternate_followup"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_stowage_study --workers 8 --evaluations 7200 --fallback-evaluations 4800 --output-dir "$run_dir/rffqm_stowage_study"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_stop_control --workers 4 --output-dir "$run_dir/rffqm_stop_control"
conda run --no-capture-output -n origami python -m folding_demo.rffqm_stop_sensitivity --workers 4 --output-dir "$run_dir/rffqm_stop_sensitivity"
conda run --no-capture-output -n origami python -m folding_demo.material_threshold_study --workers 5 --output-dir "$run_dir/material"
conda run --no-capture-output -n origami python -m folding_demo.enclosure_redesign_study --output-dir "$run_dir/enclosure"
conda run --no-capture-output -n origami python -m folding_demo.crease_control_study --output-dir "$run_dir/crease_control"
```

## Code map

| Area | Where to look |
|---|---|
| Mesh, engine adapter, and geometry | [adapter.py](folding_demo/adapter.py), [geometry.py](folding_demo/geometry.py), [checks.py](folding_demo/checks.py) |
| Formulation and SLSQP | [config.py](folding_demo/config.py), [evaluate.py](folding_demo/evaluate.py), [optimize.py](folding_demo/optimize.py), [optimize_nonuniform.py](folding_demo/optimize_nonuniform.py) |
| Deployment, coverage, and collision checks | [deployment.py](folding_demo/deployment.py), [projected_coverage.py](folding_demo/projected_coverage.py), [screen_collisions.py](folding_demo/screen_collisions.py), [collisions.py](folding_demo/collisions.py) |
| Search and folding diagnostics | [layout_search.py](folding_demo/layout_search.py), [coverage_epigraph.py](folding_demo/coverage_epigraph.py), [near_closure_creases.py](folding_demo/near_closure_creases.py) |
| RFFQM precision and fixed stowage | [rffqm_precision.py](folding_demo/rffqm_precision.py), [rffqm_refined_verification.py](folding_demo/rffqm_refined_verification.py), [rffqm_stowage_box.py](folding_demo/rffqm_stowage_box.py) |
| Experiments and regression tests | [folding_demo/](folding_demo/), [tests/](tests/), [contributor conventions](AGENTS.md) |

Each study document describes its parameters, input artifacts, and full
reproduction command. The [submission review](docs/Submission-Review.md)
lists retained dependencies, regenerated exports, and defensive review findings.

## Supporting studies

- [Uniform baseline](docs/Uniform-Miura-Baseline.md), [one-angle milestone](docs/Nonuniform-Miura-Milestone.md), and [sampled collision screen](docs/Sampled-Collision-Screen.md)
- [Matched-budget benchmark](docs/Matched-Budget-Benchmark.md), [material sweep](docs/Material-Budget-Sweep.md), and [activation windows](docs/Deployment-Window-Study.md)
- [Panel layout sweep](docs/Panel-Layout-Sweep.md), [layout verification](docs/Layout-Verification.md), and [width/material trade-off](docs/Width-Material-Study.md)
- [Deployed coverage](docs/Deployed-Coverage-Study.md), [compactness/coverage trade-off](docs/Compactness-Coverage-Study.md), and [layout coverage](docs/Layout-Coverage-Study.md)
- [Constraint sensitivity](docs/Constraint-Sensitivity-Study.md), [near-closure study](docs/Near-Closure-Study.md), and [4×4 transfer](docs/Near-Closure-Transfer-Study.md)
- [Folding animation](outputs/material_threshold_animation/folding_comparison.mp4) and [final comparison image](outputs/material_threshold_animation/final_comparison.png)

## License and attribution

The adapter uses Alon Sardas’s RFFQMOrigami at commit
`9a9566f0fb0f636c02ac07138a07fa027c78a133`. Its numerical core and
checksum manifest are included with the upstream attribution and GPLv3
license. The project code is GPL-3.0-only.
[Attribution](third_party/RFFQMOrigami/UPSTREAM.md) ·
[Vendor license](third_party/RFFQMOrigami/LICENSE) · [Project license](LICENSE)
