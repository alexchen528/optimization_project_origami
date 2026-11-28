# Panel layout at 38% deployed coverage

This study compares 4×4, 4×6, and 6×4 panels with uniform Miura and the
existing one-angle family (delta in [−15°, 15°]). All cases require at least
44.25 × 30 cm of deployed span over the sampled 85°–95° activation window.
Coverage is the union of the projected panels clipped to a 44.25 × 30 cm
target in the anchor XY plane, divided by the target area. The target is
centered on each design's projected bounding box at 90° and remains fixed
throughout its activation window. Folded footprint is the enclosing rectangle
in the same anchor frame at exactly 180°.

## Methods

Each layout and family runs two objectives at the 1075, 1085, and 1100 cm²
shared sheet-area caps. The first minimizes folded footprint with one
38% coverage inequality per solve activation. The second maximizes t with
one inequality requiring coverage ≥ t at each solve activation and a
120 cm² folded footprint cap. Both use the existing panel limits, relative
guard, SLSQP settings, and five solve activations. Distinct geometry is cached
by exact parameters, with the auxiliary-variable probes reusing geometry.

Each layout and family gets 1024 scrambled Sobol reference draws, with seeds
63041–63046 in layout and family order. The span and edge floors set the
sample scale. A round receives up to 12 ratio-quartile multistart slots and
2400 new local geometry evaluations, including failed evaluations.
Transfer starts occupy slots within the same budget. These include previous
winners from the matching layout, independently rebuilt pilots, neighboring
sheet-cap winners, and the target cap's verified uniform winners at delta=0.
The pilot estimates and the independent replays are recorded in the report.
The three source artifacts are checked against their committed versions.

Candidates are rebuilt against the original cap, span, and coverage or
footprint limits. Finalists receive a 401-state deployment check, 19-state
geometry check, and 361-state collision screen. A missed off-grid coverage
minimum can trigger one extra solve round with the flagged angle. The
verification report preserves signed margins, sampled minima, geometry
evaluation counts, active constraints, and finalist results.

A verified witness from either objective qualifies for compact recovery
when its footprint is at most 120 cm² and its coverage is at least 38%.
For each layout, up to three extra sheet-cap values bisect the widest
remaining qualifying bracket across the two families. The new caps are
shared by both objectives and families. Lower tested caps without a
qualifying witness remain unresolved. The footprint rankings also allow a
verified design from either task to supply the smallest observed footprint
at 38%.

## Results

Both scratch designs passed an independent rebuild at the 1100 cm² cap.
Measured footprints and coverage were **98.38615 cm² and 38.00021%** for
4×4, and **83.33824 cm² and 38.61998%** for 4×6. Both pairs agree with the
scratch values at the reported precision.

The smallest verified packages meeting 38% are below. Values are folded
footprints in cm², with uniform / one-adjustment results.

| Sheet-area cap (cm²) | 4×4 | 4×6 | 6×4 |
|---:|---:|---:|---:|
| 1075 | unresolved / **423.29** | unresolved / unresolved | unresolved / unresolved |
| 1085 | unresolved / 416.79 | unresolved / **84.48** | unresolved / 292.48 |
| 1100 | 441.24 / 98.39 | 90.94 / **83.34** | 301.39 / 286.96 |

The winning layout shifted from 4×4 at 1075 to 4×6 at 1085, and 4×6
retained the lead at 1100. The 6×4 one-adjustment result beat 4×4 at
1085, then 4×4 moved ahead at 1100. At 1100, one adjustment cut the
38%-coverage footprint by 77.70% for 4×4, 8.36% for 4×6, and 4.79%
for 6×4 relative to the corresponding uniform designs. The 1100 cm²
4×6 winner used 1099.99474 cm² and covered 38.61998%. The material cap,
30 cm length requirement at 95°, minimum panel edge, and 80° maximum
acute-equivalent corner were active in the guarded solve.

The best verified coverage under a 120 cm² footprint was **37.57052%**
at 1075 (4×4 one adjustment), **38.12583%** at 1085 (4×6 one adjustment),
and **38.68311%** at 1100 (4×6 one adjustment). The corresponding
footprints were 98.78, 85.75, and 88.26 cm². At 1100, the angle adjustment
increased worst sampled coverage by 0.53847 percentage points on 4×6
and by 0.57637 points on 4×4. All six 6×4 searches with the 120 cm²
footprint cap remained unresolved at the shared material caps.

| Layout and family | Lower tested cap without a qualifying witness (cm²) | First tested passing cap (cm²) | Actual footprint (cm²) |
|---|---:|---:|---:|
| 4×6, one adjustment | 1080 | 1085 | 84.48 |
| 4×4, one adjustment | 1085 | 1086.875 | 99.92 |
| 4×6, uniform | 1092.5 | 1096.25 | 91.06 |

The two layouts with qualifying recovery brackets each received three
additional cap values, shared between families. The 4×4 uniform and
both 6×4 families remained unresolved for the joint 38% / 120 cm²
requirement. The study verified 38 of 60 cases across shared and refined
caps. No finalist triggered a coverage-angle retry. The 720 starts used
41432 distinct local geometry evaluations. All 123 tests passed.
Conclusions concern the tested search budgets and sampled states of the
ideal zero-thickness model.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.layout_coverage_study --workers 8
conda run --no-capture-output -n origami python -m pytest -q
```

See [summary CSV](../outputs/layout_coverage_study/summary.csv),
[first passing caps](../outputs/layout_coverage_study/first_passing_caps.csv),
[shared-cap layout rankings](../outputs/layout_coverage_study/layout_rankings.csv),
[verification report](../outputs/layout_coverage_study/report.json), and
[footprint plot](../outputs/layout_coverage_study/footprint_at_38_percent.png).
