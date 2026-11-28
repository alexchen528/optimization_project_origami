# How close to fully folded is close enough?

The saved 4×6 uniform design first reaches the illustrative 4 cm package height
at **176.170°**. The one-adjustment design reaches it at **177.599°**, about
**1.43° later**, despite having the smaller footprint at 180°. The flat crease
pattern predicts which hinges lag in each design. At a matched crease residual
the height ranking reverses, so an enclosure study should measure height directly.

| Design | Exact 180° footprint (cm²) | Height at 177° (cm) | Largest crease residual at 177° | Activation at 4 cm (shortfall from 180°) | Height at 10° maximum crease residual (activation) |
|---|---:|---:|---:|---:|---:|
| Uniform | 90.9445 | 3.1370 | 5.6225° | 176.1700° (3.8300°) | 5.5629 cm (174.6577°) |
| One adjustment | 83.3381 | 4.9792 | 17.1511° | 177.5987° (2.4013°) | 2.9086 cm (178.2592°) |

## Height allowance

Height decreased at every consecutive sampled activation for both designs.
Each had one bracketed 4 cm crossing, with the sampled states on the
higher-activation side fitting the allowance. The brackets were 176.15°–176.20°
and 177.55°–177.60°. Over the full sampled 177°–180° interval both were tallest
at 177°. Signed margins (4 cm minus worst height) were **+0.8630 cm** for
uniform and **−0.9792 cm** for one adjustment. Both extend almost entirely to
negative anchor z in this interval. At 177°, the z ranges were
`[−3.1370, 0]` and `[−4.9792, 0]` cm to displayed precision.

The replay reproduces all supplied sanity checks at their stated precision.
The largest difference from those rounded inputs was 0.0030 cm in height
(uniform at 177°) and 0.0025° in angle (uniform crease residual at 177°).
Actual material, 180° footprint, and worst sampled coverage also reproduced
the saved report values on this run.

![Package height versus activation with the 4 cm crossings and the 177°–180° band shaded](../outputs/near_closure_study/height_vs_activation.png)

## Which creases close last?

The engine seeds `gamma_3` at grid vertex `(1, 1)`, along the segment toward
`(1, 0)`. That is crease **7–8** between panels 0 and 6 in the saved row-major
mesh. The equivalent horizontal fold propagated across that row is what the
engine rotates. With an edge directed from lower to higher vertex ID, the
signed fold `ρ` is the rotation from the consistently wound right-panel
normal to the left-panel normal about that edge. The input hinge measures
`ρ = −γ` in this convention. The minus sign follows from rotating the
right side while measuring from right to left. [Pinned engine implementation](../third_party/RFFQMOrigami/origami/RFFQMOrigami.py#L58)

For each of the 38 interior hinges, the measurement used
`s = edge_unit · (normal_right × normal_left)` and
`c = normal_right · normal_left`. The signed fold is `atan2(s, c)`.
The remaining rotation is `atan2(|s|, −c)`, which evaluates small residuals
directly. At flat, every remaining rotation was 180° and the normals aligned.
At exactly 180° input, the normals opposed and the largest remaining rotation
was below `6e−16` rad. The two signs of a fully closed fold represent the same
geometry, so the exact endpoint is recorded by residual.

For prediction, the sector angles came only from the flat XY rays at each
degree-four vertex. Label the rays E, N, W, S in increasing grid column,
increasing row, decreasing column, and decreasing row order. Let `αv` be
the E–N sector and `βv` the N–W sector. The prescribed Miura branch makes E
and W equal in signed half-angle tangent, and N and S opposite. With N as
Evans' minor crease 1 and W as major crease 2, their Eq. (2.5) uses sectors
`βv` and `π−αv`. Substituting and inverting gives
`tan(ρN/2) / tan(ρW/2) = −cos((αv+βv)/2) / cos((αv−βv)/2)`.
Multiplying these signed ratios through the crease graph gives each hinge's
ratio `k` to the input hinge. Thus the smallest `|k|` gives the largest
remaining rotation for every interior activation. [Evans et al., §2.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4593671/#RSOS150067S2)

- **Uniform.** The 18 horizontal hinges have `|k| = 1`. All 20 row-direction
  hinges tie for last with `|k| = cos(alpha) = 0.533263`.
- **One adjustment.** The horizontal hinges again have `|k| = 1`. Sixteen
  row-direction hinges have `|k| = 0.394088`. The four in zero-based column 2
  have `|k| = 0.173647` and close last. Their IDs are **2–9, 9–16, 16–23,
  and 23–30**.

For each design the prediction and mesh measurement agreed on the entire
lagging set at all 294 interior states checked. Worst residual errors were
`4.33e−13°` for uniform and `6.17e−13°` for one adjustment. The greatest
relative multiplier disagreement across alternate paths was `2.11e−15` and
`3.11e−15`, respectively, among 90 directed relation checks per design.
The measured input-crease magnitude matched the input angle to within
`4.27e−13°` across both replays.

![Same-scale flat patterns with vertex IDs, the input crease, and the measured lagging sets](../outputs/near_closure_study/flat_crease_map.png)

The adjustment concentrates the largest residual in one column, and that
column is substantially farther from closure at the same input angle.
Package height measures how all hinge rotations and panel lengths place the
outermost vertices. At 177°, the lowest vertex is 0 for uniform and 29 for one
adjustment. At a matched 10° maximum, twenty uniform hinges are still at 10°
and its other hinges are at 5.34°. In the adjusted design only four hinges are
at 10°, sixteen are at 4.42°, and the other eighteen are at 1.74°. This explains
why a larger maximum crease residual at fixed input can coexist with a
smaller package height at fixed maximum residual. The two replays also use
different panel lengths and base angles, so the height difference is a
comparison of the saved designs as a whole.

## What the last degree predicts

With input shortfall `s = 180° − γ`, fit height `H = h₁s` and footprint
`A = A(180°) + a₂s²` by least squares using only the 109 states from 179°
up to but excluding 180°. The intercepts use the ideal flat-folded endpoint.

- **Uniform.** `h₁ = 1.04756 cm/°`, `a₂ = 0.217885 cm²/°²`. Predicted
  heights were 2.09512 and 3.14268 cm at 178° and 177°, with signed errors
  of +0.00153 and +0.00567 cm (prediction minus measurement). Predicted
  footprints were 91.81603 and 92.90546 cm², with errors of −0.00034
  and −0.00192 cm².
- **One adjustment.** `h₁ = 1.67549 cm/°`, `a₂ = 0.263923 cm²/°²`.
  Predicted heights at 178° and 177° were 3.35097 and 5.02646 cm, with errors
  of +0.01285 and +0.04724 cm. Predicted footprints were 84.39383 and
  85.71345 cm², with errors of +0.00224 and +0.01260 cm².

The largest errors within the fitted degree were 0.00075 cm and 0.000048 cm²
across the two designs. Extending the fit to 177° kept the height error below
1% and the footprint error below 0.013 cm². The same vertices set all six
bounds from 177° through 179.996° at the declared tolerance. Within 0.003°
of closure other XY vertices joined the existing extremum sets as they
approached ties. No bound-setting vertex was replaced in the sampled range,
so the held-out errors are consistent with higher-order curvature.

## Saved inputs, grids, and checks

Both designs are the verified `minimize_footprint_at_38_percent` winners at
the 1100 cm² cap, from source revision
`72524b1c9930aeab80d8da2d3d6ada8ce98e63c0`. The CSV selects the cases and
the JSON supplies their exact `(a, b, alpha, delta)` in repository units and
radians. The source file hashes are in the replay report.
[Saved summary](../outputs/layout_coverage_study/summary.csv) ·
[Saved report](../outputs/layout_coverage_study/report.json)

- **Uniform** `(0.5000000000005987, 1.0835903654299353, 1.008343155502797, 0)`.
  Actual sheet area 1099.995237 cm². Worst sampled deployed spans
  45.421387 × 30.000145 cm, and coverage 38.144649% at 95°.
- **One adjustment**
  `(0.535761415153961, 0.8479278663618337, 1.1657214452634947, 0.230542956331121)`.
  Actual sheet area 1099.994740 cm². Worst sampled deployed spans
  45.684403 × 30.000137 cm, and coverage 38.619975% at 95°.

The saved requirements were spans of at least 44.25 × 30 cm and at least 38%
coverage of a 44.25 × 30 cm target over the 401-state 85°–95° grid, plus the
original sheet and panel limits. The replay reused the last-panel anchor
(row 3, column 5) and centered the target once at nominal 90°. It used
0.05° increments from 170° through 180°, 0.01° from 179° through 180°, and
0.001° in the last 0.01°, for 290 unique states per design. Prediction checks
added 15°, 45°, 90°, 135°, and 160° and excluded the exact endpoints from
signed prediction comparisons. Folded dimensions are in centimeters.

All near-closure states and threshold probes passed the dimensionless
`1e−10` rigidity and planarity check. Both designs passed the existing
19-state geometry checks. The crease tie tolerance is `1e−10` rad, vertex
extremum tolerance is `1e−8` cm, and Brent's absolute angle tolerance is
`1e−10` degrees. The run used Python 3.12.16, NumPy 2.5.4, SciPy 1.18.1, and
the pinned engine revision `9a9566f0fb0f636c02ac07138a07fa027c78a133`.

The full repository suite passed with **136 tests**, including the new
multiplier, endpoint, lagging-set, and sampled-crossing regressions and the
vendored checksum check. Both exported figures were inspected. The source
study reported no collision flags at its sampled states for either design.
This replay adds no collision screen. Open issues for the enclosure redesign
are panel and hinge thickness, clearances, enclosure placement and insertion
path, and behavior between sampled states.

## Reproduce

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.near_closure_study
conda run --no-capture-output -n origami python -m pytest -q
```

[Summary CSV](../outputs/near_closure_study/summary.csv) ·
[Activation measurements](../outputs/near_closure_study/activation_measurements.csv) ·
[Per-crease measurements and predictions](../outputs/near_closure_study/crease_measurements.csv) ·
[Replay and fit diagnostics](../outputs/near_closure_study/report.json) ·
[Run command](../outputs/near_closure_study/reproduce.txt)

The result supports proceeding to an enclosure-constrained redesign. If the
mechanism can stop anywhere from 177° to 180°, impose the 4 cm height
allowance over that range and evaluate width and length at the same states.
The smaller 180° footprint alone would have selected the saved design that
exceeds the height allowance at 177°.
