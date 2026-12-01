# General boundary inputs and folding modes for 4×4 RFFQM

The best verified footprint was **86.060845 cm²** on the historical mode. Absolute boundary inputs reduced G's 86.060879 cm² footprint by **0.000034 cm²**, below the 0.002868 cm² spread between the two saved verified G designs. The practical result was a tie. None of the eight explored alternate modes verified a design under the same requirements.

| Design | Folded XY (cm) | Footprint (cm²) | Sheet (cm²) | Worst deployed XY (cm) | Worst coverage |
|---|---:|---:|---:|---:|---:|
| Saved G | 17.477671 × 4.924047 | 86.060879 | 1,001.047909 | 40.000182 × 30.000170 | 38.665392% |
| A · Best historical mode | 17.477665 × 4.924047 | 86.060845 | 1,001.048106 | 40.000190 × 30.000174 | 38.665397% |
| B · Alternate modes | — | Unresolved | — | — | — |

The A result changes only the second bottom segment, by +0.00001 cm. The X-maximum vertex moves from (0,0) to (0,2). The other rectangle extrema stay at (4,3) for minimum X, (1,0) for minimum Y, and (4,1) for maximum Y. The same 5 cm left-length limits, 24 lower-edge incidences, and 32 upper-corner incidences were active in both. A starts 1 and 31 visited the same finite-difference point from the same seed. Recovery checks from other seeds did not independently verify that reduction. Both designs use nine interior signs of −1 and the signed 24-hinge pattern `+-+----+--++++-++----+--`, ordered by lexicographically sorted vertex-ID pairs.

![Common-scale flat and fully folded comparison of the verified designs](../outputs/rffqm_general_boundary/comparison.png)

## Where the alternate candidates stopped

| Search | Interior signs by row | Geometry evaluations | Best guarded footprint (cm²) | Finalist outcome |
|---|---|---:|---:|---|
| A | `--- / --- / ---` | 95,459 | 85.565864 | 1 of 31 independent checks passed |
| B1 | `--- / +++ / +++` | 2,511 | 106.972558 | 3 path rejections |
| B2 | `--- / --- / +++` | 1,756 | 93.391504 | 11 path rejections |
| B3 | `--- / --- / +++` | 1,025 | — | No guarded finalist |
| B4 | `--- / +++ / ---` | 2,481 | 135.120126 | 6 path rejections |
| B5 | `+-- / +++ / +--` | 4,021 | — | No guarded finalist |
| B6 | `+-+ / +-+ / +-+` | 1,937 | — | No guarded finalist |
| B7 | `-+- / -+- / -+-` | 7,881 | 287.562932 | Standard collision screen rejected 1 |
| B8 | `--+ / --+ / ---` | 4,488 | — | No guarded finalist |

B2 and B3 had different measured hinge senses despite matching interior signs. B used 26,100 evaluations in total. Of the 20 alternate finalists rejected by the path checks, 12 exceeded agreement with the pinned engine, five exceeded geometry tolerances, and three exceeded the measured signed crease check. The B7 candidate passed the 19-state path and reached the 361-state screen. It recorded 2,707 confirmed crossing reports over panel pairs and states, starting with panels 8 and 10 at 38.5°, plus 851 separately inconclusive reports. No alternate candidate reached the 522-state screen. A's 30 rejected independent checks were inconclusive only on the dense near-closure screen. The saved references and A winner passed both collision screens and the full deployment and geometry checks.

## Boundary inputs and comparability

The adapter supplies absolute (alpha, beta) pairs at (0,0), (1,0), (2,0), (3,0), (4,0), (0,1), (0,2), (0,3), and (0,4) in that order. These are the five columns of `angles_left` followed by the four columns of `angles_bottom`. Each side's four segment lengths run outward from (0,0). Only the nine L-boundary signs are supplied. Marching computes the remaining signs, and folding uses the nine at rows and columns 1–3. The terminal seed signs at (4,0) and (0,4) affect only the far mesh strips and their compatibility. They can affect the flat outline, so both were enumerated.

There are three prescribed corner vertices, each with one physical panel corner. The second sector input at (0,0) and the alpha inputs at (4,0) and (0,4) are fictitious sectors used in marching. They are retained as seed inputs because the recurrence can use them to construct later vertices. The far corner (4,4) supplies no seed. The beta and sign computed there have no downstream geometry or folding use once marching completes. The padding row and column in the folding sign array are unused. Physical mode identity uses the measured signed rotations around the 24 hinges, together with the marched interior signature, so a changed boundary sign alone gives no evidence of a new mode.

No common Miura reference angle or offset cap applies. Each input sector can range from 10⁻⁶ to π − 10⁻⁶ radians. The adapter rejects physical half-angle numerator or denominator factors below 10⁻⁸ and keeps the pinned marcher's compatibility and singularity checks. The eight lengths remain independent. The two saved G designs and the uniform reference matched vertex for vertex at the six replay states and retained their deployed spans, material, footprints, and both sampled collision outcomes. Their footprints were 86.060879, 86.063746, and 115.396489 cm².

The activation crease is edge 5–6, or (1,0)–(1,1), in every trial. Signed rotation uses the right-to-left panel normals about that edge in ascending vertex order and measures −γ. The independent path uses the stable half-angle arithmetic, checks the measured signed local laws at 45°, 90°, and 135°, and compares intermediate coordinates with the unmodified pinned fold engine. Endpoint closure and last-panel anchor stability are checked in the same frame as the benchmark.

A mixed-sign pilot example with interior rows `--- / --- / +++` passed all 19 geometry states, the input-crease and signed-law checks, and the unmodified-engine comparison. Its largest signed-law residual was 2.90 × 10⁻¹¹ rad and its largest scaled coordinate difference was 2.20 × 10⁻¹². It exceeded the engineering limits. A rejected mixed-sign probe had a sector pair at (3,3) separated by 0.002921 rad, where the direct arccos expression lost precision. The largest scaled coordinate discrepancy over the folded mesh was 9.60 × 10⁻¹⁰ at γ = 0.15 rad. The unscaled discrepancy dropped from 1.69 × 10⁻⁹ to 9.32 × 10⁻¹² model units by γ = 2.8 rad. The separate signed-law check also rejected some mixed candidates at the existing tolerance. All comparisons kept the original acceptance thresholds.

## Pilot and search budget

| Bounded pilot stage | Seed–sign pairs passing | Assignments with at least one |
|---|---:|---:|
| Sampled | 17,920 | 512 |
| Compatible angle marches | 9,197 | 512 |
| Valid flat meshes | 5,044 | 458 |
| Within the panel limits | 3 | 1 |
| Valid deployed and closed geometry | 2,383 | 394 |
| Numerically feasible at the original solve-grid thresholds | 3 | 1 |

The panel-limit count is measured on the flat mesh. The deployed and closed geometry count includes out-of-range panels. The pilot enumerated all 512 binary assignments for the nine supplied signs. Each used the same 35 angle-and-length vectors, three exact incumbents and 32 sampled vectors with Sobol seed 94322. The sampled vectors included 24 asymmetric incumbent perturbations and eight absolute-angle draws from 20° to 160°. A missing seed establishes only that no compatible example was found in this pilot. Marching produced 138 distinct interior sign patterns. The geometry replays saw 253 distinct 24-hinge sign patterns.

Search A used 32 starts, including the three incumbents and Sobol draws near and farther from them, with seed 94323. It held the historical interior and physical crease signs. Search B selected eight pilot modes, four by normalized constraint violation with footprint as the tie-breaker and four for diversity by Hamming distance between measured crease signs. Each selected mode used six starts and its most promising boundary sign assignment, held fixed in every solve. Incompatible perturbations backtracked toward a compatible seed.

The SLSQP evaluation ceilings were 3,600 per start in A and 2,400 per start in B, or 115,200 maximum geometry evaluations for each search. Finalists were shortlisted by retaining up to three separated points per start and keeping the best 40 in A or 12 per B mode. Separation was a maximum coordinate change of 3 × 10⁻⁵ after scaling lengths by 1.5 model units and angles by π. These pools were checked in footprint order, with verification continuing after a rejection. Incumbent transfers were eligible in A. A second recovery was sought within 0.05 cm² from a separate start.

The benchmark kept the 5–20 cm panel edges, 30°–80° acute-equivalent corners, 1,048.379401448461 cm² material cap, and 40 × 30 cm deployed spans over 85°–95°. SLSQP used the established one-sided solve guards and exact 180° fixed-frame footprint objective. Finalists used the original thresholds, 401 deployment states, 19 path states, and 361- and 522-state collision screens. Coverage was measured on the same fixed 40 × 30 cm deployment target as the prior study.

The results apply to the continuous samples, selected alternate modes, numerical tolerances, and sampled zero-thickness folding states in this run.

## Reproduce

```sh
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_general_boundary.py
conda run --no-capture-output -n origami python -m folding_demo.rffqm_general_boundary --workers 6
conda run -n origami python -m pytest -q
```

[Sign coverage](../outputs/rffqm_general_boundary/sign_coverage.csv) · [Effort and outcome per mode](../outputs/rffqm_general_boundary/per_mode.csv) · [Final results](../outputs/rffqm_general_boundary/summary.csv) · [Full-precision evidence](../outputs/rffqm_general_boundary/verification.json) · [Comparison figure](../outputs/rffqm_general_boundary/comparison.png)

All three focused tests were included in the full suite of 174 passing tests. The full suite verified the pinned-engine checksums.
