# Independent boundary lengths in the 4×4 RFFQM study

**Independent bottom lengths tied the verified control. Adding independent left lengths also tied it.** Both searches retained D at **97.928842 cm²**, a **15.14% saving** relative to the audited uniform Miura. The winning geometry matched D vertex for vertex. In a separate verified E result, shortening the fourth bottom segment reduced sheet use and deployed width while leaving the folded rectangle essentially the same.

| Family | Winning source | Folded area (cm²) | Change vs. D (cm², %) | Saving vs. uniform | Sheet area (cm²) | Worst deployed XY (cm) | Worst coverage | Largest panel (cm²) | Footprint / largest panel |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| D · Control | Saved D | 97.928842 | 0, 0% | 15.137070% | 1,046.135152 | 42.273381 × 30.000136 | 40.060% | 78.253858 | 1.251425 |
| E · Independent bottom | Verified D transfer | 97.928842 | 0, 0% | 15.137070% | 1,046.135152 | 42.273381 × 30.000136 | 40.060% | 78.253858 | 1.251425 |
| F · Independent sides | Verified D and E transfers, identical | 97.928842 | 0, 0% | 15.137070% | 1,046.135152 | 42.273381 × 30.000136 | 40.060% | 78.253858 | 1.251425 |

For all three winners, the four left lengths were (5.282859, 5.282859, 5.282859, 5.282859) cm and the four bottom lengths were (12.232903129, 12.232903129, 12.232903544, 12.232903544) cm in engine order. The folded rectangle was 19.887913 × 4.924038 cm. The worst spans and coverage occurred at 95°. The original width, length, and material margins were +2.273381 cm, +0.000136 cm, and +2.244250 cm². The four shared edges along mesh column 2 reached the 5 cm minimum. Their incident panels in zero-based columns 1 and 2 also reached the 80° corner limit, giving eight edge incidences and 16 corner incidences. Every winning length was within ±25% of its side mean, and the conditional envelope re-solve never triggered. [Exact parameters, lengths, and signed margins](../outputs/rffqm_boundary_lengths/summary.csv)

![Winning flat patterns and folded outlines on the same physical scale](../outputs/rffqm_boundary_lengths/comparison.png)

## What the search found

| Family | Ordinary starts | Solver-success starts | Distinct geometry evaluations | Geometry failures | Independent candidates verified / checked |
|---|---:|---:|---:|---:|---:|
| E | 64 | 47 | 74,667 | 7 | 2 / 6 |
| F | 64 | 51 | 75,600 | 8 | 0 / 13 |

The run took 266 seconds, including 134 seconds for the ordinary search. D had the smallest footprint in the guarded candidate pools. E verified two distinct search candidates at 97.928929 and 97.928959 cm². Its best independent design used 1,003.457 cm² of sheet and deployed to a minimum width of 40.105 cm, with 38.802% worst sampled coverage. A separate geometry replay isolated the fourth bottom segment. Changing just that length in D from 12.233 to 10.060 cm cut measured sheet use by 42.802 cm² and changed the folded area by less than 10⁻⁹ cm². The folded XY extrema still defined the same rectangle to that precision.

F’s best guarded footprint, 97.928967 cm², was within 0.000126 cm² of D and had an inconclusive near-closure screen. All 17 rejected independent checks were inconclusive near closure. There were zero confirmed crossings and zero unexpected contacts in these checks. D and both transfers passed both screens.

## Experiment

D is the verified control from commit `07c1d3a`. E replaces its common bottom length and redistribution parameter with four direct bottom lengths and keeps a common left length. F uses four direct lengths on each side. The lengths are in marching-engine order, starting at the common corner and moving along mesh row 0 for the bottom and column 0 for the left. Each boundary segment is bounded to 5–20 cm. The same edge and acute-equivalent corner limits apply to the measured panels throughout the mesh. All three families share the prescribed Miura branch and the same sector angle formulation at bottom column 1, with each of δ + s and δ − s bounded by ±15°.

D reproduced from the exact saved parameters. Lifting D into E with `b * [1+t, 1+t, 1-t, 1-t]` and E into F with four copies of `a` gave identical vertices at 0°, 90°, 179.91773°, and 180° for both the saved D and a separate example with `t = 0.15` and `s = 0.04` rad. Both lifts preserved material and footprint. A test with four distinct lengths on each side checked the measured boundary order, saved-value reconstruction, and passage of the inputs to the deployment, geometry, and collision verifiers. [Previous design-space study](RFFQM-Design-Space.md)

The six-worker run used 64 scrambled Sobol starts per family with seed 61963. The first 24 perturbed D and the next eight perturbed the verified uniform reference by up to 0.7 cm per length and 2° per angle, clipped to the variable bounds. The remaining 32 explored the full length and base-angle ranges, with initial δ and s in ±7.5°. E and F shared their first left length, four bottom lengths, and three angles at every start. F used three further Sobol coordinates for its other left lengths. The verified D was independently checked in E and F, and the verified E was independently checked in F.

The objective was the enclosing XY rectangle at exactly 180° in the last-panel frame. The original limits were a 1,048.379401448461 cm² material cap and deployed XY spans of at least 40 × 30 cm over 85°–95°. Searches used the prior SLSQP settings and relative 5 × 10⁻⁶ solve guard. Rebuilt finalists faced the original thresholds, 401 deployment states, 19 geometry states, and the existing 361- and 522-state collision screens. Coverage is the minimum sampled projected union inside a 40 × 30 cm target registered once at 90°. The footprint-to-largest-panel ratio compares each design with its own geometric lower bound.

The result applies to these start budgets, angle controls, physical bounds, prescribed branch, and sampled zero-thickness folding states.

## Reproduce

```sh
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_boundary_lengths.py
conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_lengths --workers 6
conda run -n origami python -m pytest -q
```

[Full-precision summary](../outputs/rffqm_boundary_lengths/summary.csv) · [Per-start results](../outputs/rffqm_boundary_lengths/per_start.csv) · [Verification and source revision](../outputs/rffqm_boundary_lengths/verification.json) · [Reproduction command](../outputs/rffqm_boundary_lengths/reproduce.txt)

All five focused tests and all 167 tests in the full suite passed, including the pinned-engine checksum check.
