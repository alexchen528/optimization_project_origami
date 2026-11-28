# 4×6 enclosure-constrained redesign

One adjustable boundary angle retained a **6.13% folded-footprint saving**
under the 4 cm height allowance over sampled stops from 177° to 180°.
That is **5.57 cm²** smaller than the verified uniform package and
**2.23 percentage points** below the original 8.36% saving.

| Design | Footprint at 180° (cm²) | Worst height (cm) | Worst input | Signed height margin (cm) | Actual sheet (cm²) | Worst deployed coverage |
|---|---:|---:|---:|---:|---:|---:|
| Uniform, before | 90.9445 | 3.13701 | 177° | +0.86299 | 1099.99524 | 38.14465% |
| One adjustment, before **(height failure)** | 83.3381 | 4.97922 | 177° | **−0.97922** | 1099.99474 | 38.61998% |
| Uniform, after | 90.9445 | 3.13700 | 177° | +0.86300 | 1099.99382 | 38.14461% |
| One adjustment, after | **85.3702** | **3.99998** | 177° | **+0.00002** | 1099.99450 | 38.56490% |

![Stowage height curves for both families before and after redesign, with a horizontal line marking 4 cm](../outputs/enclosure_redesign_study/height_vs_activation.png)

## What changed

The uniform design was already below the height cap throughout the sampled
window. Its winning SLSQP archive point changes the endpoint area by only
0.000018 cm². The parameters were effectively unchanged at
`a = 5.00000 cm`, `b = 10.83590 cm`, `alpha = 57.7738°`, and `delta = 0°`.
All 20 row-direction hinges still tie for last. The uniform before and after
curves coincide at the scale of the figure.

For one adjustment, `a` shifted from 5.35761 to 5.35369 cm and `b` grew from
8.47928 to 8.66462 cm. The base angle `alpha` fell from 66.79092° to 65.60590°
and `delta` fell from 13.20914° to 11.59425°. The four hinges in zero-based
column 2 (2–9, 9–16, 16–23, 23–30) still close last. Their measured remaining
rotation at 177° fell from 17.1511° to 13.4818°, consistent with the smaller
sector-angle adjustment and a faster-closing column at the same input. These
changes accompanied a **0.97924 cm** height reduction and a **2.03207 cm²**
increase in fully folded footprint. The replay compares all four parameters
together.

The redesigned uniform and adjustable packages had maximum sampled XY
dimensions of 21.5758 × 4.3061 cm and 17.5685 × 4.9739 cm, respectively.
These are stowage measurements. At deployment, the adjustable winner's
minimum spans were 45.66940 × 30.00015 cm, with signed margins of
+1.41940 cm, +0.00015 cm, and +0.56490 percentage points for width, length,
and coverage. Its original sheet margin was +0.00550 cm². The height
at 177°, material, deployed length at 95°, and lower panel-edge limit were
active within the guarded solve tolerance.

## Experiment and checks

The before-redesign controls are the two verified 4×6
`minimize_footprint_at_38_percent` designs at the 1100 cm² sheet cap.
The layout summary identifies the rows and the layout report supplies
full-precision parameters. The runner checks both inputs against revision
`72524b1c9930aeab80d8da2d3d6ada8ce98e63c0` and records their hashes.
[Layout coverage study](Layout-Coverage-Study.md) · [Near-closure study](Near-Closure-Study.md)

The objective remains the enclosing XY area at exactly 180°, in the fixed
last-panel anchor frame. Both families retain the 1100 cm² material cap,
44.25 × 30 cm minimum deployment spans, 38% minimum projected-union coverage,
and the panel and parameter limits. The coverage rectangle stays centered at
each design's nominal 90° bounding-box center across the 85°–95° window.
The one-adjustment family keeps `delta` within ±15°.

The only new physical constraint is `max(z) − min(z) ≤ 4 cm` in that same
frame. SLSQP adds one height inequality at each of 177°, 178°, 179°, and 180°,
alongside the five existing deployment activations. The existing relative
guard of `5e-6` gives a solve height allowance of 3.99998 cm. Finalists are
rebuilt on 301 stowage states at 0.01° spacing, and checked against the original
limits with signed margins retained. Height comes from the folded vertices,
and width and length are measured in the same frame. The verification also
uses the existing 401-state deployment check, 19-state geometry check, and
361-state collision screen. A missed dense violation at an off-grid angle
can trigger one extra round at the augmented solve grid.

Each family had the same budget of 1,024 scrambled Sobol draws, 12 starts,
and up to 2,400 new local geometry evaluations. The seeds were 63043 for
uniform and 63044 for one adjustment. The runner uses the existing analytic
sizing, ratio-quartile start selection, and SLSQP settings. Failed local
geometry evaluations count against the budget and exact cache hits count
once. Each saved design uses a start slot. The feasible uniform control also
stays in the finalist pool, and the best verified uniform design is rebuilt
with `delta=0` as an adjustable-family candidate and start.

Both searches used 12 starts. Uniform used 447 distinct local geometries and
one adjustment used 535, including one failed geometry in the adjustable
search. Of the 1,024 reference draws per family, 1,024 uniform and 841
adjustable draws supplied sized starts for ranking. The first ranked
finalist passed in each family. The uniform winner came from the archive of
start 10 (Sobol draw 538), and the adjustable winner came from start 9
(Sobol draw 738). The independently verified `delta=0` transfer reproduced
90.94448 cm² and 3.13700 cm of height. It remained a feasible fallback and
the nonzero adjustment beat it by 5.57427 cm².

The tallest sampled state was 177° for all four designs. Neither new
finalist triggered a refinement. Both passed the 401-state deployment and
19-state geometry checks, and the 361-state collision screens recorded no
flagged events at sampled states. All **139 tests passed** with
`python -m pytest -q`. The new tests exercise the direct height constraint,
the dense control replay, and the off-grid retry trigger.

## Reproduce

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.enclosure_redesign_study
conda run --no-capture-output -n origami python -m pytest -q
```

[Four-design summary](../outputs/enclosure_redesign_study/summary.csv) ·
[Verification details](../outputs/enclosure_redesign_study/verification.json) ·
[Per-start outcomes](../outputs/enclosure_redesign_study/per_start.csv) ·
[Run command](../outputs/enclosure_redesign_study/reproduce.txt)

For the tested search budgets and sampled ideal zero-thickness states, a
single boundary adjustment gives a verified 6.13% footprint advantage
under the height allowance. Its 0.00002 cm margin comes from the numerical
guard. A physical enclosure still needs clearance for panel and hinge
thickness and a check of behavior between sampled states.
