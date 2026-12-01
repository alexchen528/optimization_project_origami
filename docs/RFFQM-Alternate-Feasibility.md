# Feasibility-first follow-up for alternate 4×6 folding modes

**T2 verified on 4×6 and beat the historical mode at 50% coverage after matched confirmation.** The T2 package measured **69.566266 cm²**, 6.151196 cm² smaller than the historical mode's 75.717462 cm². The smaller package covered 53.10018% at its worst sampled deployment state.

| Mode | Highest verified worst coverage | Best footprint at 45% (cm²) | Best footprint at 50% (cm²) | First block |
|---|---:|---:|---:|---|
| T2 | 55.55465% | **69.566266** | **69.566266** | — |
| Historical A | 50.59590% | 69.823146 | 75.717462 | — |
| P1 | Unresolved | Unresolved | Unresolved | Span-only panel edge check |
| P2 | Unresolved | Unresolved | Unresolved | Span-only panel edge check |

T2's best package is 8.12% smaller than A's at 50% and 0.37% smaller at 45%. The matched 50% run improved A from the saved 79.838465 cm². The 45% comparison uses A's saved verified control. At 50% the T2 and A footprint winners used 943.91 and 960.01 cm² of sheet, respectively. Their minimum deployed spans were 41.5868 × 31.2780 cm and 45.2429 × 30.0371 cm. T2's highest-coverage witness measured 85.549681 cm² folded. The archive records the separate sources for highest coverage and smallest footprint.

## Controls and the repeated crossing

The two historical 4×6 controls reproduced at 69.823146 cm² for the 45% floor and 79.838465 cm² for the 50% floor. Their minimum sampled coverage was 45.081760% and 50.489748%, respectively. The best rejected T2 design reproduced at 70.632453 cm² and crossed at 179.961° between zero-based panels 2 and 20, at panel grid coordinates (0,2) and (3,2). The existing classifier and both independent precision levels confirmed the crossing. The audit loads the full-precision transfer archive from commit `9cd3626942ba4f8e981a234bafdb4ffdd71acb5a` and checks its contents against Git before running. [Layout transfer study](RFFQM-Layout-Transfer.md)

Panels 2 and 20 crossed in all eight archived T2 rejects and gave the first confirmed crossing in six. Panels 4 and 22 crossed first in the other two. Twelve pairs crossed in every reject, and 36 pairs crossed in at least one. The starts therefore shared a recurring blocker and could also move the first crossing to another pair.

## Repair and confirmation results

The first span-only repair verified T2 at 83.988562 cm² and 54.92986% coverage. The separating-axis gap for panels 2 and 20 increased to +0.44496 cm at the original 179.961° witness, where both precision levels classified the repaired pair as disjoint. This witness already cleared the 40% and 47.5% continuation steps. The footprint search ran at 45% and 50%.

At 45%, the ordinary search's 67.675482 and 68.964419 cm² candidates started crossing at panels 4 and 22. The first compactness repair produced a 69.566990 cm² design from a separate Sobol start. Its measured 53.10027% coverage made it eligible at 50%. The second pass added eight newly observed pair-state terms. A 67.674960 cm² candidate still crossed at panels 4 and 22 at 179.931°. The constrained sample for that same pair was 179.755°. All repair activations selected in this run were in the established dense collision grid and were checked there.

The matched confirmation spent 3,600 geometry evaluations per mode. T2 reconfirmed the compact result through a warm start, and A's best verified alternative remained 6.15 cm² larger. Three distinct Sobol starts yielded verified T2 designs. One reached the compact result, and the subsequent footprint refinements came from that same line of starts.

| Mode | Span-only ordinary + repair | 45% ordinary + repair | 50% ordinary + repair | 50% confirmation |
|---|---:|---:|---:|---:|
| T2 | 3,600 + 1,200 | 3,600 + 2,400 | 3,600 + 0 | 3,600 |
| P1 | 3,600 + 0 | — | — | — |
| P2 | 3,600 + 0 | — | — | — |
| Historical A | — | — | — | 3,600 |

P1 and P2 produced no guarded engineering-feasible candidate, before finalist collision screening. In their closest evaluated designs, the limiting edges were 4.997321 cm on panels 21 and 22 for P1 and 4.999986 cm on panels 2 and 3 for P2, against the 5 cm lower limit. The original panel tolerance was applied. Their continuation remains unresolved. The footprint and collision findings are for these bounded searches over the sampled ideal zero-thickness states.

## Search and verification

The study reranked the saved 4×6 pilot by engineering violation and paths sampled at 23 activations, with up to three low-violation pilots per signed mode. It screened 98 pilot seeds. Mode selection favored candidates within 3% engineering violation and then favored paths with fewer confirmed crossing pairs and other flags. The alternates were T2 and two distinct signed hinge patterns, P1 and P2. P1 is the transfer study's T1. P2 shares T2's interior sign array and has a different physical hinge signature. The full signatures, pilot seed origins, and shortlist are in the archive.

All solves preserve the selected interior and signed hinge patterns. The benchmark retains the exact 1,048.379401448461 cm² sheet cap, 5–20 cm panel edges, 30°–80° acute-equivalent corners, and minimum 40 × 30 cm projected spans over 85°–95°. The 40 × 30 cm coverage target is registered at 90° in the last-panel frame. After the no-floor feasibility search, the continuation uses 40%, 45%, 47.5%, and 50% requirements. A verified witness can satisfy a floor ahead of the continuation. The two reporting floors at 45% and 50% still get a footprint refinement if reached. An unresolved stage stops further escalation for that mode. The no-floor search minimizes material area and the coverage-floor searches minimize the enclosing XY rectangle at exactly 180°. Original feasibility is checked on a separate 401-state grid.

The ordinary budget is 3,600 actual geometry evaluations per mode and active stage, with up to 900 per solve and 40 attempted starts. Each mode uses saved 4×6 pilot seeds and independent scrambled Sobol perturbations with base seed 490811. Compatible steps back toward their seed after a failed reconstruction. Warm starts retain any verified witnesses. Failed geometry and numerical derivatives count against the budget. Pilot setup, sparse screens and final verification are separate. Short solves are replenished. Each round screens up to 18 candidates on the sparse path and rebuilds up to three finalists using the independent verifier. The finalist selection includes leading objective and path ranks and a separate Sobol start when available.

The targeted repair budget is up to 2,400 geometry evaluations per mode and active stage, split over at most two passes. It runs when a crossing blocks a first witness or a smaller package. The compact rejected designs can start the repair solve directly. The repair adds signed separating-axis inequalities for pairs with no common mesh vertex at confirmed crossing activations, with up to eight new pair-state terms per pass and the original T2 witness state in the first span-only repair. It uses a positive guard of twice the screen's loose length threshold and scales the solve margins by the flat mesh diameter. At 179.961° for panels 2 and 20, the unguarded score was −0.00012910 cm for the rejected T2 and +0.00434773 cm for the historical 45% winner. The guard is for optimization. Finalists use the 19-state geometry path, 361-state collision grid, 522-state near-closure grid, precision escalation, and the additional repair activations outside those grids. The repair excludes exactly 180°, which keeps its endpoint stacking convention.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_alternate_followup --workers 8 --evaluations 3600 --repair-evaluations 2400 --output-dir outputs/rffqm_alternate_followup
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_alternate_followup.py tests/studies/rffqm_modes/test_rffqm_layout_transfer.py tests/studies/rffqm_modes/test_rffqm_precision_followup.py tests/core/test_collisions.py
conda run -n origami python -m pytest -q
```

[Per-mode CSV](../outputs/rffqm_alternate_followup/per_mode.csv) · [Per-stage effort](../outputs/rffqm_alternate_followup/per_stage.csv) · [Full-precision verification and rejection evidence](../outputs/rffqm_alternate_followup/verification.json.gz) · [Saved command](../outputs/rffqm_alternate_followup/reproduce.txt)

All 32 focused tests and all 192 tests in the full suite passed. The exported evidence was checked against the search counts, material cap, deployment grid, and both collision grids. The saved transfer evidence and pinned folding engine were read-only inputs.
