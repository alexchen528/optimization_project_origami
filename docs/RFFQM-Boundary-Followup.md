# Precision follow-up for 4×4 RFFQM boundary modes

**The 85.565864 cm² candidate verified, and alternate mode B2 verified at 92.949579 cm².** The smallest verified footprint was **85.565847 cm²** on the historical mode, **0.494998 cm² (0.575%) smaller** than the previous 86.060845 cm² result.

| Design | Folded XY (cm) | Footprint (cm²) | Sheet (cm²) | Worst deployed XY (cm) | Worst coverage |
|---|---:|---:|---:|---:|---:|
| Previous historical winner | 17.477665 × 4.924047 | 86.060845 | 1,001.048106 | 40.000190 × 30.000174 | 38.665% |
| Best historical result | 16.814825 × 5.088715 | 85.565847 | 898.422950 | 40.000382 × 30.000133 | 38.257% |
| Best alternate result, B2 | 16.875177 × 5.508065 | 92.949579 | 977.022021 | 41.486863 × 32.228035 | 53.250% |

The historical winner used the previously inconclusive design as a seed. A separate start verified 85.753065 cm², independently recovering a reduction relative to the previous winner. The two targeted recovery starts did not reproduce the minimum within the declared 0.02 cm² window. B2's two perturbed starts independently verified the same physical mode at 93.108588 and 93.297796 cm². The B2 interior sign rows were `--- / --- / +++` and the signed hinge pattern was `+-+----+--++++-++-++--++` in lexicographic edge-ID order with edge 5–6 as the input.

The best historical result cleared 357 near-closure flags at both precisions. The best B2 result cleared 688 standard-grid and 38 near-closure flags, all confined to shared features or permitted endpoint stacking on recheck. Neither verified design had a confirmed crossing, unexpected contact, or unresolved pair on the full sampled grids and the nearby probes.

## Replaying the saved evidence

All inputs came from the full-precision evidence at commit `02f9436`. The replay first reproduced the 86.060845 cm² passing design and independently confirmed the B7 crossing between panels 8 and 10 at 38.5°. The 85.565864 cm² candidate's first inconclusive state was at 179.796° on the shared crease of panels 9 and 13. At both higher precisions the common line segment was confined to that crease. All 360 primary flags resolved to 312 shared-edge and 48 shared-vertex contacts. Both nearby rechecks of each flag also passed when in range, including two exact-endpoint stacking events.

| Saved case | First blocking evidence in the earlier run | Precision replay outcome |
|---|---|---|
| Historical 85.565864 | 179.796°, panels 9 and 13, inconclusive | All flagged contacts resolved and both screens passed |
| B1 best | 112.5°, panel 12, scaled planarity error 1.14057 × 10⁻¹⁰ | Motion verified. Crossing between panels 0 and 15 at 179.987° |
| B1 next | 0.15 rad, upstream error 5.89024 × 10⁻⁹. Largest local law difference at crease 13–18 | Motion verified. Crossing between panels 0 and 15 at 179.979° |
| B2 best | 123.75°, panel 14, scaled planarity error 1.05913 × 10⁻¹⁰ | Motion verified. Crossing between panels 0 and 13 at 179.896° |
| B2 next | 0.15 rad, upstream error 6.91893 × 10⁻⁹. Largest local law difference at crease 18–23 | Motion verified. Crossing between panels 0 and 13 at 179.876° |
| B7 control | 38.5°, panels 8 and 10, confirmed interior crossing | Confirmed independently at both precisions |

The angle and length inputs were rebuilt at 55 and 85 decimal digits. An independent fold propagated signed tangent-half-angle factors over the hinge graph, then applied rigid transformations on a panel tree rooted at the fixed last panel. Alternate hinge paths and repeated shared vertices had to agree. Folded normals checked every signed crease, including the physical input at edge 5–6. For the upstream discrepancies, a separate replay reevaluated the arccos crease laws on the same float64 flat mesh. At 0.15 rad it reduced the B1 and B2 next-candidate disagreements to 1.04 × 10⁻¹⁴ and 1.14 × 10⁻¹⁴ in scaled coordinates. This isolated numerical error in the original crease-law evaluation for those cases. The independently rebuilt paths also met the rigidity, planarity, signed-rotation, and input-angle checks.

The existing pair screen found flags on its full grids. To resolve inconclusive flags, the independent predicate intersected the two panel planes and clipped their common line by both convex panels. It clipped the polygons directly in the coplanar case. Clearance required agreement at both precisions on the flagged state and on in-range probes offset by ±0.05°. The only allowed contact outcomes were disjoint panels, contact confined to an original shared feature, or stacking at exactly 180°. Confirmed crossings remained rejections, and precision disagreements stayed unresolved.

## Bounded expansion

The search reused the saved 512-assignment pilot. It ranked seeds by maximum normalized engineering-constraint violation and used measured signed hinge patterns to select additional modes. B1 and B2 retained their best saved finalists as starts. The expansion included eight modes absent from the prior optimization. A mode could use up to three distinct boundary assignments, with the signs held fixed for each local solve. The scrambled Sobol seed was 254163, and the configurable default was 2,200 geometry evaluations per start. The historical mode used eight starts and each alternate mode used five. The ranked shortlist kept up to eight historical finalists or four per alternate mode. The recovery step used up to two separately perturbed starts for the leading design in each class.

The run optimized **15 modes**, including **14 alternate modes**. It used 51,318 geometry evaluations across 78 main starts and 4,603 more across four recovery starts. Only A and B2 reached full verification. The per-mode CSV shows the furthest stage reached by each mode, and the verification file records the activation, crease or panel IDs, and classification for each disputed state.

All acceptance checks retained the 5–20 cm panel edges, 30°–80° acute-equivalent corners, 1,048.379401448461 cm² material cap, and 40 × 30 cm deployed spans over 85°–95°. The footprint used the fixed last-panel frame at exactly 180°. Finalists faced the 401-state deployment grid, the existing 19-state path check, and the 361- and 522-state collision screens, with independent precision evidence for disputed states. Coverage uses the same registered target as the previous study. These results apply to the sampled states and the tested search budget.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_followup --workers 6 --evaluations-per-start 2200
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_precision_followup.py
conda run -n origami python -m pytest -q
```

[Per-mode results](../outputs/rffqm_boundary_followup/per_mode.csv) · [Full-precision inputs and verification evidence](../outputs/rffqm_boundary_followup/verification.json) · [Saved command](../outputs/rffqm_boundary_followup/reproduce.txt)

All six focused tests and all 180 tests in the full suite passed. The full suite checked the pinned-engine checksums.
