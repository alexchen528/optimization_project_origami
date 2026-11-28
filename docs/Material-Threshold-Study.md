# Sheet-area threshold for the 4×4 compact package

The inverse problem asks for the smallest sheet area that still produces
at least 38% deployed coverage in a folded package of at most 120 cm².
It uses the existing 4×4 one-adjustment Miura family with delta in
[−15°, +15°]. The original target and minimum spans are 44.25 × 30 cm.
The target is centered on the projected bounding box at 90° and kept
fixed in the anchor frame for the sampled 85°–95° deployment window.
Folded footprint uses the enclosing rectangle at exactly 180°.

## How the search was run

- Rebuild the four saved winners from both objectives at the 1085 and
  1086.875 cm² sheet caps. Use each saved design's original requirements
  when checking its replay. The committed source is read-only and its
  SHA-256 hash is recorded.
- Minimize measured sheet area directly at 37.95%, 38%, and 38.05%
  coverage. A redundant 8000 cm² ceiling permits use of the shared
  evaluator. A valid panel with edges at most 20 cm has area at most
  400 cm² by splitting it along a diagonal and bounding each triangle.
  The ceiling is above the resulting 6400 cm² geometric upper bound on
  total area.
- Use the existing five solve angles and relative guard of 5×10⁻⁶.
  The guarded spans are 44.25022125 and 30.00015 cm, the footprint cap
  is 119.9994 cm², and the central coverage floor is 38.00019%.
  Panel and parameter bounds retain their existing tolerances.
- Use 1024 reference Sobol shapes with seed 73109 and span-based sizing.
  Each target uses at most 12 starts and 2400 new local geometry
  evaluations per round. The four saved designs and ratio-quartile Sobol
  starts cover both sides of a/b=1. Each start's solver return and
  guarded-feasible archive are recorded separately. Keep verified
  feasible starts in the ranked material pool and flag solver returns
  that use more material than a verified start.
- Rebuild the ranked finalists independently under the original physical
  limits. Use the same 401-state deployment, 19-state geometry, and
  361-state collision verification. A missed off-grid coverage violation
  can add one activation and trigger a single retry. The JSON preserves
  all signed panel edge and corner margins, and the per-design CSV
  summarizes the most restrictive margin for each panel limit.

## Results

The four saved designs reproduced their footprint, worst coverage, material
use, and a/b ratio exactly. Each worst sampled coverage was at 95°.

| Prior cap (cm²) | Prior objective | Sheet used (cm²) | Footprint (cm²) | Coverage | a/b |
|---:|---|---:|---:|---:|---:|
| 1085 | Maximize coverage under 120 cm² | 1084.99534 | 100.32279 | 37.939183% | 0.42877 |
| 1085 | Minimize footprint at 38% | 1084.99518 | 416.79125 | 38.608836% | 2.79099 |
| 1086.875 | Maximize coverage under 120 cm² | 1086.87032 | 100.61486 | 38.008370% | 0.43053 |
| 1086.875 | Minimize footprint at 38% | 1086.86872 | 99.91529 | 38.000171% | 0.42287 |

The observed jump was a switch between two geometries. At the lower
cap, the best saved compact design fell short of 38% by 0.060817
percentage points. The verified design that reached 38% there had a>b
and a 35.82 × 11.63 cm folded rectangle. The inverse search found an
a<b design requiring 1086.64782 cm² of sheet, with a 19.94 × 5.04 cm
folded rectangle. It cleared 38% with 100.58 cm² of folded footprint.
The figure shows the two projected unions and folded outlines.

| Required coverage | Lowest verified sheet area (cm²) | Footprint (cm²) | a/b |
|---:|---:|---:|---:|
| 37.95% | 1085.29264 | 100.36907 | 0.42905 |
| 38.00% | 1086.64782 | 100.58018 | 0.43032 |
| 38.05% | 1088.00270 | 100.79166 | 0.43159 |

The 38% witness used 0.00218 cm² less than the 1086.65 cm²
interpolation prediction and 0.22089 cm² less than the saved
99.91529 cm² passing package. The table gives verified upper bounds
on the true minimum sheet area. It supplies no material lower bound.

All three inverse winners had the same active limits in the guarded
solve. These were the deployed width, length, and coverage at 95°,
and the 80° acute-equivalent panel corner. The 120 cm² footprint limit
had 19.41982 cm² of slack at 38%. The original signed width, length,
and coverage margins there were +0.0002334 cm, +0.0001465 cm, and
+0.0001618 percentage points. Relative to the guards, the margins
were +0.0000122 cm, −0.0000035 cm, and −0.0000282 percentage points.
Those guarded shortfalls were within the existing normalized numerical
feasibility tolerance. The minimum edge was above 5 cm by 0.12098 cm.

Raising coverage by 0.01 percentage points cost an estimated
0.271038 cm² from below and 0.270975 cm² from above. The ratio a/b
increased slightly, with the same compact geometry regime and active
limits. At each target, nine a<b starts and three a>b starts returned
guarded-feasible compact designs with SLSQP success. No solver return
used more material than the best independently verified feasible
start for its target. The finalists passed the 401-state deployment,
19-state geometry, and 361-state collision checks without activation
refinement. All 127 tests passed. These findings concern the tested
search budget and geometric projections at sampled zero-thickness states.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.material_threshold_study --workers 5
conda run --no-capture-output -n origami python -m pytest -q
```

See the [per-design CSV](../outputs/material_threshold_study/designs.csv),
[per-start CSV](../outputs/material_threshold_study/per_start_results.csv),
[verification report](../outputs/material_threshold_study/report.json),
[mechanism figure](../outputs/material_threshold_study/mechanism.png),
and [saved command](../outputs/material_threshold_study/reproduce.txt).
