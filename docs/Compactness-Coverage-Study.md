# Compactness and deployed coverage with two boundary adjustments

The study maximizes the worst sampled deployed coverage of a 4×4 Miura mesh
at folded footprint caps of 120, 150, 250, and 450 cm², and in a case with
no folded footprint cap. Every case keeps the 1075 cm² material cap, the
44.25 × 30 cm minimum spans, and the 85°–95° activation window. The target
is a fixed 44.25 × 30 cm rectangle centered on the candidate's projected
bounding box at 90°. Coverage is the area of the projected panel union
inside that rectangle divided by its area. The objective for the package
constraint remains the enclosing footprint in the anchor frame at exactly
180°.

## Design families and search budget

Uniform Miura has both adjustments fixed to zero. The existing one-angle
family perturbs both entries at bottom-boundary column 1, and the new
family also changes both entries at column 2, with zero-based indices.
Each adjustable angle ranges independently over ±15°. With the second
adjustment at zero, the vertices, folded states, and measured coverage
and other metrics reproduced the one-adjustment results exactly in the
regression checks. A second adjustment of −3° produced a distinct
compatible geometry, with a passing 19-state path and agreement with the
pinned engine at representative interior activations.

Use 1024 independently scrambled Sobol reference shapes per family, with
seeds 52721, 52722, and 52723. Size each shape once using the existing
span and edge floors and measure its grid coverage at the resulting scale.
Every family and cap gets the same allowance of 12 starts and 2400 new
geometry evaluations per round. Exact parameter keys share geometry
across starts and across changes to the auxiliary variable. Use
ratio-quartile selection after reserving slots for saved designs,
verified winners at neighboring caps, and verified simpler-family
candidates extended by zeros. The committed 98.11 and 423.29 cm² designs
are also rebuilt as independent reference checks, and the report keeps
their signed margins to each folded footprint cap.

SLSQP minimizes −t with t in [0,1]. At each of the five solve activations,
coverage minus t must be nonnegative. The span, sheet, and folded
footprint limits use the existing relative 5×10⁻⁶ guard during search.
Finalists are rebuilt against the original thresholds and ranked by
verified coverage. They receive independent 401-state deployment,
19-state geometry, and 361-state collision checks. If the dense minimum
falls below the solve-grid t at an off-grid activation, add the angle
and re-solve once. Report the dense coverage and its signed margin to
the searched t.

## Results

All 15 cases produced verified designs. Each table entry gives the worst
sampled coverage and the actual folded footprint in cm².

| Footprint cap (cm²) | Uniform | One adjustment | Two adjustments |
|---:|---:|---:|---:|
| 120 | 36.57372% / 120.00 | 37.57052% / 98.78 | 37.61120% / 110.00 |
| 150 | 36.65068% / 120.92 | 37.57052% / 98.78 | 37.61120% / 110.00 |
| 250 | 36.65068% / 120.92 | 37.57052% / 98.78 | 37.61120% / 110.00 |
| 450 | 37.55085% / 449.31 | 38.18995% / 423.29 | 38.18995% / 423.29 |
| None | 37.55086% / 449.31 | 38.18995% / 423.29 | 38.18995% / 423.29 |

Under 120 cm² the second adjustment raised the best verified coverage by
0.04068 percentage points, using 11.22 cm² more actual folded footprint
than the one-adjustment winner. It used delta1=15° and delta2=−4.32°.
The same gain held at 150 and 250 cm². The smallest verified footprint
among the tested winners that cleared 38% was 423.29 cm². The
one- and two-adjustment winners tied at that footprint and coverage,
with delta2=0 for the two-adjustment winner. Uniform reached 37.55086%
in the uncapped case.

The saved 98.11 cm² and 423.29 cm² designs independently reproduced
37.40700% and 38.18995% coverage. The run used 180 SLSQP starts and
11016 distinct local geometry evaluations across all cases. All verified
minima occurred at 95°, and the dense checks required zero retries.
All 120 tests passed. These findings concern the tested families,
search budgets, and geometric projections at sampled zero-thickness
folding states.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.compactness_coverage_study --workers 4
conda run --no-capture-output -n origami python -m pytest -q
```

Outputs include the [summary CSV](../outputs/compactness_coverage_study/summary.csv),
[verification report](../outputs/compactness_coverage_study/report.json),
[trade-off plot](../outputs/compactness_coverage_study/tradeoff.png), and
[saved command](../outputs/compactness_coverage_study/reproduce.txt).
