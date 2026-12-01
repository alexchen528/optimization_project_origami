# Does the folding-mode advantage transfer from 4×4 to 4×6?

**The 4×4 ranking reversal survived the matched-budget audit.** The historical mode led at 45% by 0.82 cm², and B2 led at 50% by 5.74 cm². On 4×6, the historical mode verified at both floors and all three tested alternate modes remain unresolved. The 4×6 comparison therefore leaves both an alternate-mode advantage at 50% and a ranking reversal unresolved.

| Layout and mode | Verified footprint at 45% (cm²) | Verified footprint at 50% (cm²) |
|---|---:|---:|
| 4×4 historical | **91.147284** | 97.700886 |
| 4×4 B2 | 91.962934 | **91.962934** |
| 4×6 historical | **69.823146** | **79.838465** |
| 4×6 T1 | Unresolved | Unresolved |
| 4×6 T2 | Unresolved | Unresolved |
| 4×6 T3 | Unresolved | Unresolved |

The historical 4×6 mode gave the smallest verified package at both floors across the study. Its 50% winner folded to 79.838465 cm², 12.12 cm² smaller than the audited 4×4 B2 winner. All five unique winning designs reached their sampled coverage minima at 95°.

| Winning design | Sheet area (cm²) | Minimum deployed X × Y (cm) | Worst coverage |
|---|---:|---:|---:|
| 4×4 historical at 45% | 865.23 | 41.4471 × 30.0004 | 45.00038% |
| 4×4 historical at 50% | 944.24 | 44.0331 × 30.0001 | 50.00029% |
| 4×4 B2 at both floors | 976.32 | 41.4581 × 32.0679 | 53.08952% |
| 4×6 historical at 45% | 901.96 | 42.1023 × 30.0008 | 45.08176% |
| 4×6 historical at 50% | 973.81 | 44.4340 × 30.3344 | 50.48975% |

![Verified folded footprint by layout and coverage floor, with unresolved alternate modes marked below the axes](../outputs/rffqm_layout_transfer/comparison.png)

## Independent starts and rejected candidates

At 45%, B2 rose from 2,029 geometry evaluations in the saved study to 8,000 in the audit. It took 29 solves across 37 attempted starts to spend that budget, compared with eight solves for the historical mode. The 45% B2 solve produced a numerical leader of 87.370546 cm². All eight checked B2 finalists in that cell had confirmed crossings near closure. The 45% B2 result in the table comes from the independent winner at 50%, which also clears 45% and improves on the saved B2 result by 0.664789 cm². A separate 50% start from the incumbent verified at 92.627102 cm² and also beat the historical 50% winner.

| Case | Independent starts with a verified finalist | Range of best verified footprint per independent start (cm²) |
|---|---:|---:|
| 4×4 historical at 45% | 2 | 91.190359–91.216502 |
| 4×4 B2 at 45% | 0 | Unmeasured |
| 4×4 historical at 50% | 2 | 97.848339–100.196955 |
| 4×4 B2 at 50% | 1 | 91.962934 |
| 4×6 historical at 45% | 2 | 71.058142–79.386432 |
| 4×6 historical at 50% | 1 | 79.838465 |

These are the best checked designs from independent Sobol perturbations. At 45%, the historical 4×6 winner came from a two-column extension, and the two independent results also beat the best 4×4 package. At 50%, the historical 4×6 winner came from a Sobol perturbation. A separate compatible pilot start verified at 84.270580 cm² and also beat 4×4 B2.

T2 produced the only guarded alternate candidates on 4×6, all at 45%. The smallest had a numerical footprint of 70.632453 cm². All eight checked T2 finalists had confirmed near-closure crossings, including panels 2 and 20 at 179.961° for the numerical leader. The evidence keeps the inconclusive pair checks alongside confirmed events. No alternate 4×6 solve reached guarded feasibility at 50%, and the nine fallback coverage solves (9,655 geometry evaluations) produced no finalist that satisfied the engineering constraints. The highest verified 4×6 coverage in the archive is **50.49943%** at **80.001609 cm²**, from a separate candidate in the historical 50% cell.

## Benchmark and controls

The study starts from commit `d1b052e5e866ce4004d4779e209da6e4c0086d49`. The adapter and independent precision reconstruction both accept the left boundary from `(0,0)` through `(4,0)`, then the bottom boundary from `(0,1)` to the last column. For 4×6 this gives four left and six bottom lengths, 11 angle pairs, and 11 boundary signs. The pinned marcher supplies the interior signs. The input hinge is always `(1,0)–(1,1)`, which is vertex pair `(5,6)` on 4×4 and `(7,8)` on 4×6. Independent panel-normal measurements give signed rotation `−γ` on this hinge. The fully folded enclosing XY rectangle is measured at exactly 180° in the fixed last-panel frame, with panel indices `(3,3)` and `(3,5)` respectively.

Both layouts keep the 5–20 cm edge limits, 30°–80° acute-equivalent corner limits, and exact 1,048.379401448461 cm² sheet cap. Minimum deployed spans are 40 × 30 cm over 85°–95°. Coverage is the projected-panel union clipped to a 40 × 30 cm target. Each design centers the target on its projected bounding box at 90° and holds it fixed across the window. The SLSQP solves use five activation samples and the existing relative 5 × 10⁻⁶ guard. Verification applies the original thresholds and the 401-state deployed grid.

The saved winners reproduce at 91.174303 and 97.703151 cm² for historical 4×4 at 45% and 50%, and 92.627723 cm² for B2 at both floors. The B2 control passes after precision reconciliation, with the same verification status as the saved run. Both precision levels reproduce the known B7 interior crossing between zero-based panels 8 and 10 at 38.5°. The 4×6 span-only control rebuilds at 93.555441 cm² folded, 1,048.374213 cm² of sheet, and 42.034171 × 30.000136 cm minimum spans. Its worst coverage is 39.8860%. Legacy and generalized fast folds coincide at all five comparison states. At 55 and 85 decimal digits, the independent path differs from the generalized fast path by at most 1.25 × 10⁻¹⁴ model length units, including the state at 179.91773° and closure. The 4×6 model has 38 interior hinges and 276 unordered panel pairs per collision-screen state. [4×4 coverage results](RFFQM-Mode-Coverage.md) · [Panel layout sweep](Panel-Layout-Sweep.md)

## Search

Two extensions of each saved historical winner and the saved B2 winner repeat a two-column motif and move the terminal corner. The initial transfer rescales the six bottom lengths to the original side total before applying segment bounds. All four historical extensions produced evaluable meshes, and both direct B2 extensions failed the float64 rigidity or planarity check. A perturbation pilot used those extended shapes and the 4×6 span control as centers. It tested 13 boundary sign assignments with 32 scrambled Sobol draws each, with seed 816431. Of 416 draws, 271 produced meshes that could be evaluated. With the span control and remarched extensions, the pilot identified 39 mode signatures. The transfer search includes the all-negative interior mode A, the two best alternate signatures by maximum normalized engineering violation and coverage shortfall at 50% (T1 and T2), and T3, selected for signed-hinge diversity among the next ten. The prescribed interior signs and the full signed hinge pattern stay fixed inside each solve. T1 and T3 share the same interior sign array and differ in the rotation signs of 12 hinges.

Each mode and floor reached 8,000 actual SLSQP geometry evaluations, with up to 1,200 per solve and 64 attempted starts. The 12 matched searches used 96,000 evaluations. The independent scrambled Sobol seed is 816433 plus 100 per floor step and the ordered mode index within each floor, starting at zero. Starts alternate between exact compatible centers and independent perturbations until the centers have been used. Compatible centers include verified designs from the same or an adjacent floor, extensions, and the best pilot geometries. Invalid perturbations are backed toward their compatible center. Short solves are replenished and exact duplicate starts skipped. Counts include geometry failures and finite-difference evaluations. The archive also reports cross-start distinct keys, since each solve has its own exact cache. Pilot, compatibility setup, dense minimizer refinement, and verification are outside the matched search count.

Ranked finalists are rebuilt before accepting any winner. The shortlist includes objective leaders and leading candidates from independent starts. If the first round has no pass, up to four further ranked candidates are checked. The one permitted dense-minimum retry adds a missed activation and uses up to 1,200 evaluations. Verified designs are eligible at every tested floor they meet. For each unresolved 4×6 mode at 50%, the bounded coverage fallback uses up to four epigraph starts of 1,400 evaluations, with the same material, span, geometry, and mode constraints. Its incumbent and new dense-verified candidates are carried into all eligible floors.

The screens use the standard 19-state geometry check, 361-state collision grid, and 522-state dense near-closure grid. The precision checks remarch from the full-precision boundary inputs, test panel rigidity, signed crease rotations and fixed anchor, and adjudicate ambiguous collision pairs at two precisions. Reported collisions and passes concern sampled zero-thickness states.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_layout_transfer --workers 8 --evaluations 8000 --max-attempts 64 --output-dir outputs/rffqm_layout_transfer
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_layout_transfer.py tests/studies/rffqm_modes/test_rffqm_general_boundary.py tests/studies/rffqm_modes/test_rffqm_precision_followup.py tests/studies/rffqm_modes/test_rffqm_mode_coverage.py
conda run -n origami python -m pytest -q
```

[Layout-by-mode CSV](../outputs/rffqm_layout_transfer/summary.csv) · [Coverage fallback CSV](../outputs/rffqm_layout_transfer/max_coverage.csv) · [Full-precision evidence, gzip JSON](../outputs/rffqm_layout_transfer/verification.json.gz) · [Saved command](../outputs/rffqm_layout_transfer/reproduce.txt)

All 16 focused tests and 187 tests in the full suite passed, including the pinned-engine checksum test. `pip check` found no broken requirements.
