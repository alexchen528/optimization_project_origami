# Folded footprint and deployed coverage across 4×4 RFFQM modes

**The historical mode gave the smallest verified package at 40% and 45%. B2 led at 50% and 53%.** The order changed between the tested 45% and 50% floors. The tested points bracket the crossover.

| Coverage floor | Historical footprint (cm²) | B2 footprint (cm²) | Smallest verified footprint (cm²) |
|---|---:|---:|---:|
| 40% | 86.099420 | 92.627723 | 86.099420 · Historical |
| 45% | 91.174303 | 92.627723 | 91.174303 · Historical |
| 50% | 97.703151 | 92.627723 | 92.627723 · B2 |
| 53% | 102.506558 | 92.627723 | 92.627723 · B2 |

The historical control reproduced at 85.565847 cm² and 38.25732% coverage. The B2 control reproduced at 92.949579 cm² and 53.24975%. Both retained their published verification outcomes. The improved B2 design came from the 53% case and cleared all four floors at 53.24147%. The same design is eligible in every B2 row.

![Verified footprint by tested coverage floor](../outputs/rffqm_mode_coverage/footprint_vs_coverage.png)

| Verified design | Sheet (cm²) | Minimum deployed XY (cm) | Worst coverage |
|---|---:|---:|---:|
| Historical at 40% | 866.44 | 40.002 × 30.000 | 40.01740% |
| Historical at 45% | 865.03 | 41.451 × 30.000 | 45.00033% |
| Historical at 50% | 944.23 | 44.033 × 30.000 | 50.00032% |
| Historical at 53% | 980.59 | 44.029 × 30.000 | 53.00030% |
| B2 at all four floors | 977.01 | 41.430 × 32.195 | 53.24147% |

At 50%, B2 saved **5.08 cm² of folded footprint** and used **32.78 cm² more sheet**. Its minimum deployed X span was 2.60 cm shorter and its minimum Y span was 2.19 cm longer. At 53%, it saved **9.88 cm² of footprint and 3.58 cm² of sheet**. All winning coverage minima occurred at 95°, and no checked finalist triggered an off-grid retry.

![Clipped projected union of the best design at the 50% floor](../outputs/rffqm_mode_coverage/deployed_50_overlay.png)

The extra modes remained unresolved at 50%. P2 and P4 produced no guarded candidates. P1 and P3 advanced to precision verification, where their finalists had confirmed near-closure collisions. Their other floors were therefore outside the run. All eight main-mode cells had verified winners at the sampled states.

## Benchmark and search

This study rebuilds the historical and B2 winners from the precision follow-up at commit `271f30c`. Their full-precision inputs and verification histories remain in the prior study. Each search minimizes the enclosing rectangle at exactly 180° in the fixed last-panel frame. It retains all 26 continuous boundary variables, the original panel limits, the 1,048.379401448461 cm² sheet cap, and minimum deployed spans of 40 × 30 cm. Each solve holds the prescribed interior and signed hinge patterns. [Precision follow-up](RFFQM-Boundary-Followup.md)

Coverage is the projected-panel union inside a 40 × 30 cm rectangle. For each candidate, the rectangle is centered on its 90° projected bounding box and held fixed across the 85°–95° window. The true coverage floor applies to the smallest value on the 401-state deployment grid. The solver starts with the five established activations and uses the existing relative 5 × 10⁻⁶ guard, including on the coverage floor. When a checked finalist misses the floor at an off-grid angle, the retry adds that sample. The run allows two such refinements per cell, each with two starts. Finalists use the established path and collision grids and the precision escalation from the follow-up.

The historical and B2 modes each get eight ordinary starts per floor, with 1,600 geometry evaluations per start and Sobol seed 241731 with deterministic per-cell offsets. Starts include the verified control, an adjacent-floor design when available, a scaled control with sheet slack, pilot seeds, and separate Sobol perturbations. The solves step through increasing floors. All verified designs are eligible at every tested floor they satisfy on their respective mode, including transfers from higher floors. Each round shortlists up to six guarded designs by footprint and start provenance. A screened incumbent can eliminate candidates more than 0.05 cm² above it.

The saved pilot is rescored at 50% using the maximum of the normalized engineering violation and coverage shortfall. The extra-mode screen takes the top two modes and up to two more with distinct signed hinge patterns from the next 12. Each gets five starts with up to 1,200 evaluations each at 50%. The other floors are run for an extra mode when that screen verifies a design.

The pilot rescored 2,383 geometries across 253 mode signatures. The study used 69,606 search evaluations. Separate starts verified historical designs at each floor, including 92.310533 cm² at 45%, which also beat B2 at that floor. B2's successive small improvements followed the same warm-start path. The results describe the verified designs found with this budget and at the sampled folding states.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_mode_coverage --workers 6 --primary-budget 1600 --extra-budget 1200
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_mode_coverage.py tests/studies/rffqm_modes/test_rffqm_precision_followup.py tests/studies/layout_coverage/test_deployed_coverage.py
conda run -n origami python -m pytest -q
```

[Mode-by-coverage CSV](../outputs/rffqm_mode_coverage/summary.csv) · [Full-precision evidence, gzip JSON](../outputs/rffqm_mode_coverage/verification.json.gz) · [Saved command](../outputs/rffqm_mode_coverage/reproduce.txt)

All 13 focused tests and all 183 tests in the full suite passed, including the pinned-engine checksum test.
