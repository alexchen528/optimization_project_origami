# 4×4 near-closure transfer test

| Saved design | Input | Largest crease residual, predicted / measured | Height, predicted / measured (cm) | Height error (cm) | Relative height error | 4 cm crossing | Worst 177°–180° height margin (cm) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform | 178° | 3.45156° / 3.45156° | 1.38897 / 1.38843 | +0.00054 | +0.039% | 174.21864° | +1.91855 |
| Uniform | 177° | 5.17605° / 5.17605° | 2.08345 / 2.08145 | +0.00201 | +0.096% | | |
| One adjustment | 178° | 11.48015° / 11.48015° | 3.26545 / 3.25142 | +0.01403 | +0.432% | 177.53306° | −0.84659 |
| One adjustment | 177° | 17.15103° / 17.15103° | 4.89817 / 4.84659 | +0.05158 | +1.064% | | |

The flat-pattern prediction identified every least-closed hinge. The
last-degree height fit captured the ranking and correctly classified both
designs against the 4 cm allowance at the held-out inputs. The compact
one-adjustment winner exceeded 4 cm at 177°, as the saved 4×6 adjustable
winner did. Errors use prediction minus measurement. Relative height errors
divide that difference by measured height.

## Saved designs and prediction protocol

The test replays the verified 4×4 `minimize_footprint_at_38_percent`
winners at the 1100 cm² sheet cap. The CSV selects the verified rows and
the JSON supplies full-precision parameters from revision
`72524b1c9930aeab80d8da2d3d6ada8ce98e63c0`. The source file hashes are
recorded with the results. [Saved summary](../outputs/layout_coverage_study/summary.csv) · [Saved report](../outputs/layout_coverage_study/report.json)

- **Uniform.** `(a, b, alpha, delta) = (1.4042992216400443, 0.600626328492925, 0.9528885833917716, 0)`. Actual sheet area **1099.99528 cm²**, folded footprint **441.23825 cm²**.
- **One adjustment.** `(a, b, alpha, delta) = (0.5232425552838593, 1.2901660299626616, 1.2257574725478284, 0.17050592904330994)`. Actual sheet area **1087.47979 cm²**, folded footprint **98.38614 cm²**.

Lengths in the tuples use repository units of 10 cm and angles use radians.
The replay used the flat last-panel frame (zero-based row 3, column 3) at
all states and reproduced the saved material and endpoint area to
`1.5e−14 cm²` or better. The 4 cm height is the total anchor-frame z span,
`max(z) − min(z)`. [Near-closure study](Near-Closure-Study.md) · [Enclosure redesign](Enclosure-Redesign-Study.md)

The prediction phase used flat sectors and the prescribed Miura branch
to propagate signed half-angle multipliers to all 24 interior hinges.
For height it fitted `H = h₁(180° − γ)` by least squares on 109 points
from 179° through 179.999°. The coplanar 180° endpoint fixes the intercept
at zero. The measured last-degree folds determine the slope. Both
predictions were saved to CSV before either held-out state was measured, and
the replay read that file back for scoring. [Saved predictions](../outputs/near_closure_transfer_study/predictions.csv)

## Which hinges lag and how the height grows

The engine input edge is **5–6** between panels 0 and 4. With the axis
directed 5→6 and the normals measured right to left, its signed fold is
`−γ`. The replay confirmed this at both held-out angles and agreed within
`1.5e−13°` across all checked interior states. The largest residual at
exactly 180° was below `6e−16 rad` for both designs. [Pinned engine implementation](../third_party/RFFQMOrigami/origami/RFFQMOrigami.py#L58)

For uniform, all **12 row-direction hinges** tie for last, with
`|k| = 0.579331` relative to the input. For one adjustment, the four
column-2 hinges **2–7, 7–12, 12–17, and 17–22** tie at `|k| = 0.173648`.
The uniform tie across rows and the concentration in zero-based column 2
transfer from 4×6. Predicted and measured lag sets matched at every checked
interior state. At the two held-out angles, the signed errors in the
largest residual had magnitude below `3e−14°`. The worst error across all
individual hinges and checked interior states was below `6e−13°`.

![Flat crease map with vertex IDs, input crease 5–6, and lagging sets at 177°](../outputs/near_closure_transfer_study/flat_crease_map.png)

The fitted slopes were **0.69448 cm/°** for uniform and **1.63272 cm/°** for
one adjustment. Both fits overpredicted by more at 177° than at 178°. At
177°, the uniform error fell from 0.00567 cm on 4×6 to 0.00201 cm on 4×4.
The adjusted error grew from 0.04724 cm to 0.05158 cm, or from about
0.95% to 1.06%. The support vertices were unchanged from either held-out
angle through the training interval. The lower bound was set by vertex 0
for uniform and vertex 21 for one adjustment. Both upper bounds came
from anchor vertices 18, 19, 23, and 24. In the broader replay, the adjusted
lower support switched from vertex 20 to 21 between the 174.30° and 174.35°
samples. That switch lies outside the fit and the held-out points. Their
errors are consistent with curvature while the same vertices set the bounds.

The adjusted design had both the larger maximum crease residual and the
larger height at the same input. At 177°, its residual was 3.31 times
uniform's and its height was 2.33 times uniform's. The height ranking
reverses at a matched 10° maximum crease residual. Uniform was 4.0149 cm
tall at 174.1969° and one adjustment was 2.8335 cm tall at 178.2592°.
At that comparison point, twelve uniform hinges were still at 10° and
the others at 5.80°. In the adjusted design, four were at 10°, eight
at 5.14°, and twelve at 1.74°. The different distribution of rotations and
the differing panel lengths place the extreme vertices at different
heights. The largest residual alone therefore gives an incomplete height
comparison.

## Height allowance and checks

Height decreased across all 290 samples per design. The 4 cm crossings
were refined within the sampled brackets 174.20°–174.25° and
177.50°–177.55°. Both designs had their worst sampled 177°–180° height
at 177°, where uniform passed by 1.91855 cm and one adjustment exceeded
the allowance by 0.84659 cm. The plot shows the measured curves and the
177°–180° interval.

![Measured height versus input with the 4 cm threshold and both crossings](../outputs/near_closure_transfer_study/height_vs_activation.png)

The replay used the 4×6 study's grid of 0.05° over 170°–180°, refined to
0.01° in the final degree and 0.001° in the final 0.01°. Both passed the
19-state path check and the rigidity and planarity checks at every
replay state and root probe (dimensionless tolerance `1e−10`). The
crease tie tolerance was `1e−10 rad`, the vertex extremum tolerance
`1e−8 cm`, and Brent's angle tolerance `1e−10°`. The replay concerns
the two saved designs and these sampled zero-thickness states.

The full repository suite passed with **143 tests**, including the
4×4 input-crease and multiplier checks and the last-degree-only fit
regressions. Both generated figures were inspected.

## Reproduce

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.near_closure_transfer_study
conda run --no-capture-output -n origami python -m pytest -q
```

[Comparison CSV](../outputs/near_closure_transfer_study/summary.csv) ·
[Activation measurements](../outputs/near_closure_transfer_study/activation_measurements.csv) ·
[Per-crease measurements](../outputs/near_closure_transfer_study/crease_measurements.csv) ·
[Diagnostics and source revisions](../outputs/near_closure_transfer_study/report.json) ·
[Run command](../outputs/near_closure_transfer_study/reproduce.txt)
