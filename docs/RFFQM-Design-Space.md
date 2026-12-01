# 4×4 RFFQM design-space study

**The audited 15.14% footprint saving held.** Length redistribution lowered the best verified footprint by 0.000024 cm² with `t = −1.70 × 10⁻⁸`, effectively equal bottom lengths. That difference was smaller than the spread among independently screened designs near the same solution. The sector-split family retained A, and the combined family matched C by transfer at `s = 0`. For B and D, the outcome relative to their respective transfers was “no verified improvement found under this search budget.” The C and D winners covered 40.060% of the target at their worst sampled activation, compared with 40.064% for A and 39.306% for uniform.

| Design | Folded cm² | Saving vs. A, cm² | Saving vs. uniform | Sheet cm² | Worst XY spans, cm | Worst coverage | Largest panel, cm² | Footprint / largest panel |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Uniform audit reference | 115.396489 | — | — | 1,048.373830 | 43.8862 × 30.000123 | 39.306% | 65.5234 | 1.7612 |
| A · One adjustment | 97.928866 | 0 | 15.137049% | 1,046.312058 | 42.2810 × 30.000132 | 40.064% | 78.2557 | 1.2514 |
| B · Sector split | 97.928866 | 0 | 15.137049% | 1,046.312058 | 42.2810 × 30.000132 | 40.064% | 78.2557 | 1.2514 |
| C · Length redistribution | 97.928842 | 0.000024 | 15.137070% | 1,046.135152 | 42.2734 × 30.000136 | 40.060% | 78.2539 | 1.2514 |
| D · Both controls | 97.928842 | 0.000024 | 15.137070% | 1,046.135152 | 42.2734 × 30.000136 | 40.060% | 78.2539 | 1.2514 |

The audited references reproduced at 115.39649 and 97.92887 cm². The minimum deployed spans were 40 × 30 cm over 85°–95°, with a sheet cap of 1,048.379401448461 cm². All winners had their worst spans and worst coverage at 95°. The four adjusted winners had eight edge incidences at the 5 cm lower limit and 16 corner incidences at the 80° upper limit. The uniform reference had 32 lower-edge incidences. The adjusted designs' worst length was active against the guarded solve limit and had a positive margin against the original limit. [Signed margins and full-precision parameters](../outputs/rffqm_design_space/summary.csv)

![Flat crease patterns and folded outlines on a common physical scale](../outputs/rffqm_design_space/comparison.png)

## Search and verification

The four families share `a`, `b`, α, and δ. A is the audited one-adjustment family. B adds a sector split `s` at zero-based bottom column 1, applying δ + s and δ − s to its two entries with each total within ±15°. C adds length redistribution `t` in [−0.25, 0.25], using `b * [1+t, 1+t, 1-t, 1-t]` in engine order. D adds both. Every family retains the original measured panel limits, branch, and material calculation. The four left edge lengths remain equal to `a`.

Each family got the same 64 scrambled Sobol base triples and SLSQP settings as the baseline audit, with seed 78421 and initial δ = 0. For zero-based start index `i`, B and D took `s` from (0°, +7.5°, −7.5°) at index `i % 3`. C and D took `t` from (0, +0.125, −0.125) at index `(i // 3) % 3`. The solve used five evenly spaced activation samples and the relative 5 × 10⁻⁶ span and material guard. Incompatible starts counted as evaluated failures. The saved audited A and the verified nested-family winners were checked separately as transfers with the added controls set to zero. [Baseline audit](Final-Baseline-Audit.md)

| Family | Search evaluations | Distinct keys | Geometry failures | Starts with a guarded result at most 0.01 cm² above winner | Best independently verified cm² |
|---|---:|---:|---:|---:|---:|
| A | 5,251 | 5,231 | 33 | 23 | 97.928866 |
| B | 61,942 | 61,942 | 5 | 24 | 97.928939 |
| C | 40,752 | 40,752 | 2 | 29 | 97.928842 |
| D | 64,629 | 64,627 | 15 | 31 | 97.928931 |

The A result was also recovered exactly by Sobol start 7. C's result came from start 3. Its repeat candidate from a separate start was within 0.000008 cm² and was inconclusive near closure. The independently verified footprints in the table span about 0.00010 cm². In a separate replay outside the ranking, setting C's `t` to zero while holding its other parameters fixed reduced the measured footprint by another 0.000001 cm². The near-closure screen then returned an inconclusive result. The measured differences and the screen's sensitivity leave the redistribution benefit unresolved at this scale.

Finalists were rebuilt from full-precision parameters and checked at the original thresholds with 401 deployment states, 19 geometry states, 361 standard collision states, and 522 near-closure collision states. Every winner passed both collision screens. The 33 rejected search checks, including independent and repeat checks, were all inconclusive near closure. There were zero confirmed crossings and zero unexpected contacts in those checks. Endpoint stacking is allowed at exactly 180°. The folded footprint is the enclosing XY rectangle in the fixed last-panel frame. Coverage is the diagnostic projected panel union clipped to a 40 × 30 cm target centered on the 90° bounding box and held fixed across the deployment grid.

The coplanar endpoint rectangle encloses every panel, and folding preserves each panel's area. The largest flat-panel area therefore bounds the footprint from below for that design. Panel areas vary across the families. These results describe the best designs found under the stated search budget on the tested branch and sampled zero-thickness states.

## Reproduction

```sh
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_design_space.py tests/core/test_folding.py tests/studies/miura/test_nonuniform.py tests/studies/miura/test_final_baseline_audit.py
conda run --no-capture-output -n origami python -m folding_demo.rffqm_design_space --workers 4
conda run -n origami python -m pytest -q
```

[Full-precision results](../outputs/rffqm_design_space/summary.csv) · [Starts](../outputs/rffqm_design_space/per_start.csv) · [Verification and source revision](../outputs/rffqm_design_space/verification.json) · [Reproduction command](../outputs/rffqm_design_space/reproduce.txt)

The focused geometry and verifier tests passed (37 tests), and the full suite passed (162 tests), including the pinned-engine checksum test.
