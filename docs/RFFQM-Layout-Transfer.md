# Does the folding-mode advantage transfer from 4×4 to 4×6?

## Benchmark and controls

The study starts from commit `d1b052e5e866ce4004d4779e209da6e4c0086d49`. The adapter and independent precision reconstruction both accept the left boundary from `(0,0)` through `(4,0)`, then the bottom boundary from `(0,1)` to the last column. For 4×6 this gives four left and six bottom lengths, 11 angle pairs, and 11 boundary signs. The pinned marcher supplies the interior signs. The input hinge is always `(1,0)–(1,1)`, which is vertex pair `(5,6)` on 4×4 and `(7,8)` on 4×6. Independent panel-normal measurements give signed rotation `−γ` on this hinge. The fully folded enclosing XY rectangle is measured at exactly 180° in the fixed last-panel frame, with panel indices `(3,3)` and `(3,5)` respectively.

Both layouts keep the 5–20 cm edge limits, 30°–80° acute-equivalent corner limits, and exact 1,048.379401448461 cm² sheet cap. Minimum deployed spans are 40 × 30 cm over 85°–95°. Coverage is the projected-panel union clipped to a 40 × 30 cm target. Each design centers the target on its projected bounding box at 90° and holds it fixed across the window. The SLSQP solves use five activation samples and the existing relative 5 × 10⁻⁶ guard. Verification applies the original thresholds and the 401-state deployed grid.

The saved winners reproduce at 91.174303 and 97.703151 cm² for historical 4×4 at 45% and 50%, and 92.627723 cm² for B2 at both floors. The B2 control passes after precision reconciliation, with the same verification status as the saved run. Both precision levels reproduce the known B7 interior crossing between zero-based panels 8 and 10 at 38.5°. The 4×6 span-only control rebuilds at 93.555441 cm² folded, 1,048.374213 cm² of sheet, and 42.034171 × 30.000136 cm minimum spans. Its worst coverage is 39.8860%. Legacy and generalized fast folds coincide at all five comparison states. The precision path agrees to within 10⁻¹⁰ model lengths at each, including the state at 179.91773° and closure. The 4×6 model has 38 interior hinges and 276 unordered panel pairs per collision-screen state. [4×4 coverage results](RFFQM-Mode-Coverage.md) · [Panel layout sweep](Panel-Layout-Sweep.md)

## Search

Two extensions of each saved historical winner and the saved B2 winner repeat a two-column motif and move the terminal corner. The initial transfer rescales the six bottom lengths to the original side total before applying segment bounds. All four historical extensions produced evaluable meshes, and both direct B2 extensions failed the float64 rigidity or planarity check. A perturbation pilot used those extended shapes and the 4×6 span control as centers. It tested 13 boundary sign assignments with 32 scrambled Sobol draws each, with seed 816431. Of 416 draws, 271 produced meshes that could be evaluated. With the span control and remarched extensions, the pilot identified 39 mode signatures. The transfer search includes the all-negative interior mode A, the two best alternate signatures by maximum normalized engineering violation and coverage shortfall at 50% (T1 and T2), and T3, selected for signed-hinge diversity among the next ten. The prescribed interior signs and the full signed hinge pattern stay fixed inside each solve. A shared interior sign array can yield different signed hinge patterns, as in T1 and T3.

Each mode and floor reached 8,000 actual SLSQP geometry evaluations, with up to 1,200 per solve and 64 attempted starts. The 12 matched searches used 96,000 evaluations. The independent scrambled Sobol seed is 816433 plus 100 per floor step and the ordered mode index within each floor, starting at zero. Starts alternate between exact compatible centers and independent perturbations until the centers have been used. Compatible centers include verified designs from the same or an adjacent floor, extensions, and the best pilot geometries. Invalid perturbations are backed toward their compatible center. Short solves are replenished and exact duplicate starts skipped. Counts include geometry failures and finite-difference evaluations. The archive also reports cross-start distinct keys, since each solve has its own exact cache. Pilot, compatibility setup, dense minimizer refinement, and verification are outside the matched search count.

Ranked finalists are rebuilt before accepting any winner. The shortlist includes objective leaders and leading candidates from independent starts. If the first round has no pass, up to four further ranked candidates are checked. The one permitted dense-minimum retry adds a missed activation and uses up to 1,200 evaluations. Verified designs are eligible at every tested floor they meet. For each unresolved 4×6 mode at 50%, the bounded coverage fallback uses up to four epigraph starts of 1,400 evaluations, with the same material, span, geometry, and mode constraints. Its incumbent and new dense-verified candidates are carried into all eligible floors.

The screens use the standard 19-state geometry check, 361-state collision grid, and 522-state dense near-closure grid. The precision checks remarch from the full-precision boundary inputs, test panel rigidity, signed crease rotations and fixed anchor, and adjudicate ambiguous collision pairs at two precisions. Reported collisions and passes concern sampled zero-thickness states.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_layout_transfer --workers 8 --evaluations 8000 --max-attempts 64 --output-dir outputs/rffqm_layout_transfer
conda run -n origami python -m pytest -q tests/test_rffqm_layout_transfer.py tests/test_rffqm_general_boundary.py tests/test_rffqm_precision_followup.py tests/test_rffqm_mode_coverage.py
conda run -n origami python -m pytest -q
```

[Layout-by-mode CSV](../outputs/rffqm_layout_transfer/summary.csv) · [Full-precision evidence, gzip JSON](../outputs/rffqm_layout_transfer/verification.json.gz) · [Saved command](../outputs/rffqm_layout_transfer/reproduce.txt)

All 16 focused tests and 187 tests in the full suite passed, including the pinned-engine checksum test. `pip check` found no broken requirements.
