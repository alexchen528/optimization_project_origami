# Local sheet-area prices for deployed width, length, and coverage

For the saved compact 4×4 one-adjustment design, an extra millimeter of
required width costs about **0.0560 cm²** of sheet locally. An extra
millimeter of required length costs about **1.6626 cm²**. An extra 0.01
percentage points of coverage costs about **0.27098 cm²**.

## Reference and derivative checks

The full-precision rebuild reproduced 1086.64782432 cm² of material,
100.58017972 cm² of folded footprint, minimum spans of 44.25023340 ×
30.00014654 cm, 38.00016178% minimum coverage, and a largest acute-equivalent
corner of 79.99999999993°. The three deployment minima occurred at 95°.
The original signed margins were +0.00023340 cm for width, +0.00014654 cm
for length, +0.00016178 pp for coverage, and +19.41982028 cm² for folded
footprint. The guarded width, length, and coverage margins were
+0.00001215 cm, −0.00000346 cm, and −0.00002822 pp, respectively.
The guarded shortfalls were within the existing numerical feasibility
tolerance. The 44.25 × 30 cm target was centered at 90° for each design
and held fixed over its activation samples. Span perturbations kept that
target size.

Use the measured sheet area A in cm² and positive feasible slacks
h=(width−W, length−L, coverage−C, corner limit−corner). Width and length
are in cm, coverage in percentage points, and the corner slack in degrees.
The convention is Lagrangian A−λᵀh, so ∇A=Jᵀλ with nonnegative
λ. An increase in a lower requirement costs λ per physical unit. A decrease
in the allowed upper corner angle costs the positive corner multiplier per
degree. Predictions for the original lower requirements account for the
change in the guarded right-hand sides.

Derivatives were measured in repository coordinates a, b, alpha, delta
using central, forward, and backward differences at step sizes 10⁻⁴,
10⁻⁵, and 10⁻⁶. Each probe measured all 401 activation samples. The
worst activation and the span support vertices stayed the same throughout
the probes. The maximum scaled disagreement among the 16 active corner
gradients was 2.63×10⁻⁹, below the declared 10⁻⁷ equivalence tolerance.
Their common row gives a combined multiplier for the corner limit.
The individual incidence multipliers are underdetermined.

After scaling the four columns by their bound ranges and the rows by
44.25 cm, 30 cm, 38 pp, and 80°, the active Jacobian had rank 4 and
2-norm condition number 5.558. At the 10⁻⁵ central stencil, the physical
multipliers were 0.560392 cm²/cm (width), 16.626284 cm²/cm (length),
27.097895 cm²/pp (coverage), and 0.242452 cm²/degree (tightening the
corner limit). All signs were positive across the stencils. The scaled
stationarity residual norm was 1.28×10⁻¹⁵. The central width price varied
by less than 8×10⁻⁸ cm²/cm across the three steps. Forward and backward
prices approached the central values as the steps decreased. The
forward-to-backward width-price gap fell from 0.000680 to 0.00000679
cm²/cm. The coverage-price gap fell from 0.000943 to 0.00000945 cm²/pp.
This convergence gave no evidence of a clipping kink at the point.
The small residual describes the fit to the four independent active rows.
The verified re-solves provide the finite-change check.

## Verified perturbations

Each span perturbation and the unchanged control was reoptimized from
four saved starts. All 20 per-start finalists passed the 401-state
deployment, 19-state geometry, and 361-state collision checks. The two
coverage comparisons independently rebuilt the saved 37.95% and 38.05%
winners. The active limits, compact regime, and 95° deployment minima
were the same in all six comparisons.

Changes are relative to the rebuilt 38% winner. Error is measured minus
predicted, in cm².

| Requirement change | Predicted | Measured | Signed error | Exceeds observed repeatability? |
|---|---:|---:|---:|---|
| Width −1 mm | −0.05604 | −0.05482 | +0.00122 | Yes |
| Width +1 mm | +0.05604 | +0.05741 | +0.00137 | Yes |
| Length −1 mm | −1.66264 | −1.65245 | +0.01019 | Yes |
| Length +1 mm | +1.66264 | +1.67311 | +0.01048 | Yes |
| Coverage −0.05 pp | −1.35490 | −1.35519 | −0.00029 | Within spread |
| Coverage +0.05 pp | +1.35490 | +1.35487 | −0.00003 | Within spread |

The unchanged control recovered the saved material and had a 0.000815 cm²
spread across verified starts. For each span contrast, the repeatability
yardstick adds the spreads at the baseline and the perturbed requirement.
The held-out contrasts use the largest measured span/control spread as a
proxy for their endpoint. The yardsticks range from 0.000816 to 0.001631 cm².
They measure observed solver variation across starts. Finite-step errors
for the span changes exceed that variation while remaining small relative
to the measured costs.

With width increased by 1 mm, a shortened by 0.113 mm and b grew by
0.314 mm. Their first-order contributions to material were −2.45 and
+2.53 cm², which nearly cancel. Alpha increased by 0.040° and delta fell
by 0.040°, making a much smaller net material contribution. With length
increased by 1 mm, a shortened by 0.089 mm and b grew by 0.441 mm. Their
contributions were −1.92 and +3.56 cm², leaving a much larger net cost.
Alpha fell by 0.073° and delta rose by 0.073°. The measured angle trades
keep the same limiting corner near 80°. This decomposition describes how
the verified re-solves changed this design while holding the other
requirements. The findings apply locally to the sampled zero-thickness
model.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.constraint_sensitivity_study --workers 8
conda run --no-capture-output -n origami python -m pytest -q
```

All 133 tests passed. See [comparison CSV](../outputs/constraint_sensitivity_study/results.csv),
[shadow prices](../outputs/constraint_sensitivity_study/shadow_prices.csv),
[predicted-versus-measured figure](../outputs/constraint_sensitivity_study/predicted_vs_measured.png),
and [full verification report](../outputs/constraint_sensitivity_study/report.json).

## Design implication

If exactly one deployed dimension can be relaxed by 1 mm, relax the
length requirement. The verified change saved **1.65245 cm²** of sheet,
about 30 times the **0.05482 cm²** saved by relaxing width by 1 mm.
