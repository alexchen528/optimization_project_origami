# RFFQM origami package optimization

How do design freedom, deployment requirements, and stopping tolerance affect the
smallest verified folded package within the tested RFFQM families?
We optimized 4×4 and 4×6 meshes under limits on sheet area, panel geometry, and
deployed spans or coverage. We measured the enclosing footprint at full closure
and the fixed box needed when the fold can stop short.

## Three findings

1. One adjustable boundary angle reduced the audited 4×4 Miura footprint by
   **15.14%**, from 115.40 to 97.93 cm² under the tight material cap and the
   85°–95° deployment window.
2. The best tested 4×4 mode changed between the 45% and 50% coverage floors.
   At 50% on the 4×6 mesh, alternate mode T2 used **8.12% less endpoint area**
   than historical mode A at matched confirmation effort.
3. With a 3° stopping allowance at selected perimeter hinges, T2 used
   **8.26% less box area** than A and both fit under 4 cm. Under the common
   177°–180° engine-input window, T2 remained unresolved under that height cap.

The shared 4×4 span/material benchmark also reproduces the expanded-angle
milestone at **86.060878665 cm² (25.42157932% below uniform)** and the later best
verified general-boundary design found at **85.565846962 cm² (25.85056265%)**.
These came from different searches. The refined original-input T2 height is
**10.747609101 cm**; the original 0.01° grid measured 10.485231148 cm.

These results describe sampled rigid, zero-thickness motion.
The [course report evidence index](docs/Course-Report-Evidence.md) gives the exact
benchmarks, full-precision designs, verification scope, and reproduction commands.

## Final numerical review

The [final numerical review](docs/Final-Numerical-Review.md) explains why the
one-angle adjustment helps: at the winner's frozen base triple, it restores
deployment feasibility while the endpoint supports and footprint stay unchanged
over the sampled range. It also records independently verified, strictly feasible
repairs preserving the 15.14%, 25.42%, and 25.85% rounded savings. Historical
parameters and tolerance-based results remain separate and unchanged.

The fresh [eleven-design replay](outputs/final_numerical_review/consolidated_replay_v2/verification_report.md)
reuses no historical verification caches and reports 181 comparisons with zero
unexplained discrepancies. The updated suite passes 226 tests.
[Mechanism figure](outputs/final_numerical_review/study_v2/one_angle_mechanism.pdf) ·
[Full-precision ablation CSV](outputs/final_numerical_review/study_v2/delta_sweep.csv)

## Replay the consolidated evidence

Start with the [final synthesis](docs/Final-Synthesis.md),
[replayed table](outputs/final_numerical_review/consolidated_replay_v2/results.csv), and
[verification report](outputs/final_numerical_review/consolidated_replay_v2/verification_report.md).
The [small registry](folding_demo/studies/consolidation/design_registry.json)
resolves eleven distinct designs to full-precision archives, retaining reused roles.
The replay rebuilds and measures every design, repeats the verification grids,
and generates all three figures. It performs no optimization and reuses no
historical verification caches. Use a new output directory:

```sh
conda run --no-capture-output -n origami python -m folding_demo.studies.consolidation.replay --workers 4 --output-dir "$(mktemp -d)/replay"
```

## Run the tests or see the animation

Use a full Git checkout and run from its root. Some studies validate their
inputs against pinned Git revisions. The [Conda environment](environment.yml)
uses Python 3.12.16 and [pinned dependencies](requirements.txt).

```sh
conda env create -f environment.yml
conda run -n origami python -m pytest -q
```

[Watch the folding animation](outputs/material_threshold_animation/folding_comparison.mp4)
or [see the final packages](outputs/material_threshold_animation/final_comparison.png).
To regenerate the animation from the saved designs, run the command below.
The renderer uses FFmpeg for MP4 when available and otherwise exports a GIF.

```sh
conda run -n origami python -m folding_demo.visualization.material_threshold_animation --output-dir "$(mktemp -d)"
```

## Find the code

- [`folding_demo/`](folding_demo/) contains the shared model adapter, geometry,
  optimization, and verification tools. Run the basic demo with
  `conda run -n origami python -m folding_demo --output-dir "$(mktemp -d)"`.
- [`folding_demo/studies/`](folding_demo/studies/) groups the experiments into
  [Miura](folding_demo/studies/miura/), [layout and coverage](folding_demo/studies/layout_coverage/),
  [RFFQM modes](folding_demo/studies/rffqm_modes/), and [stowage](folding_demo/studies/stowage/).
  Saved study commands keep their original module names.
- [`tests/core/`](tests/core/) covers the shared routines.
  [`tests/studies/`](tests/studies/) follows the study groups.

The project is [GPL-3.0-only](LICENSE). It uses Alon Sardas’s pinned
RFFQMOrigami engine. [Upstream attribution](third_party/RFFQMOrigami/UPSTREAM.md) ·
[Engine license](third_party/RFFQMOrigami/LICENSE)
