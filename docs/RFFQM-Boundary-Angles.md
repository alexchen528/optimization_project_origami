# Boundary-angle freedom in the 4×4 RFFQM study

**Bottom-angle freedom reduced the verified footprint to 86.060879 cm², down 12.12% from F.** H retained that design by transfer with all six left offsets at zero. A second G start independently verified **86.063746 cm²**, within 0.002868 cm² of the winner. The largest sector changes moved from bottom vertex (0,2) to (0,3). The package narrowed by 2.410 cm in folded X and its Y extent stayed within 0.00001 cm of F.

| Design | Source | Folded XY (cm) | Footprint (cm²) | Sheet area (cm²) | Minimum deployed XY (cm) | Worst coverage |
|---|---|---:|---:|---:|---:|---:|
| F · Control | Saved F | 19.887913 × 4.924038 | 97.928842 | 1,046.135152 | 42.273381 × 30.000136 | 40.060% |
| E · Material witness | Saved independent E | 19.887920 × 4.924041 | 97.928929 | 1,003.457231 | 40.105118 × 30.000144 | 38.802% |
| G · Bottom offsets | Sobol start 32 | 17.477671 × 4.924047 | 86.060879 | 1,001.047909 | 40.000182 × 30.000170 | 38.665% |
| H · Bottom and left offsets | Verified G transfer | 17.477671 × 4.924047 | 86.060879 | 1,001.047909 | 40.000182 × 30.000170 | 38.665% |

The worst spans and coverage in the table occurred at 95°. G used **45.09 cm² less sheet** than F, with **1.395 percentage points lower** sampled coverage. Its footprint was **25.42% smaller** than the audited uniform Miura. At essentially F's footprint, E separately verified a sheet saving of **42.68 cm²** and a coverage decrease of **1.258 percentage points**. H's selected design had the same material and coverage as G.

![Flat crease patterns and folded outlines at the same physical scale](../outputs/rffqm_boundary_angles/comparison.png)

## What changed in the winning geometry

Offsets below are in degrees and ordered (alpha, beta) at each physical mesh vertex. The remaining bottom adjustments in G were under 0.00016° in magnitude. G's first two bottom lengths were about 14.005 cm and its last two were about 8.811 cm, compared with F's four lengths near 12.233 cm.

| Input vertex | F | E | G and H |
|---|---:|---:|---:|
| Bottom (0,1) | (0, 0) | (0, 0) | (−0.000137, −0.000152) |
| Bottom (0,2) | (+11.238925, +11.238925) | (+11.230993, +11.230993) | (+0.000142, +0.000155) |
| Bottom (0,3) | (0, 0) | (0, 0) | (+13.750827, +13.750824) |
| Left (1,0), (2,0), (3,0), each | (0, 0) | (0, 0) | (0, 0) |

| Outer edge at 180° | F | E | G and H |
|---|---|---|---|
| X minimum | (4,3) | (4,3) | (4,3) |
| X maximum | (0,0), (0,2), (0,4) | (0,2) | (0,0) |
| Y minimum | Rows 1 and 3, all columns | Rows 1 and 3, all columns | (1,0) |
| Y maximum | Rows 0, 2 and 4, all columns | Rows 0, 2 and 4, all columns | (4,1) |

Ties use the geometry tolerance scaled by the longer folded dimension. F and E reached eight lower-edge and 16 upper-corner incidences. G and H reached 24 incidences at the 5 cm edge limit and 32 at the 80° acute-equivalent corner limit. All four left segments were at the 5 cm lower bound within tolerance. Panels in zero-based columns 0, 1, and 2 had active corners. The measured largest panel fell from 78.254 cm² in F to 68.960 cm² in G and H. [Active panel IDs, margins, and exact parameters](../outputs/rffqm_boundary_angles/summary.csv)

## Search outcomes

| Family | Starts | Solver successes | Distinct search evaluations | Geometry failures | Independent candidates verified / checked |
|---|---:|---:|---:|---:|---:|
| G | 64 | 62 | 81,724 | 18 | 2 / 18 |
| H | 64 | 41 | 183,144 | 250 | 0 / 7 |

The broad pilot produced compatible geometry on 10 of 16 draws for G and 4 of 16 for H. In the ordinary run, 22 of the 32 broad pairs needed backtracking. Seventeen accepted half of the sampled displacement and five accepted one quarter. The prep records contain 11 failed checks for G and 27 for H. All 32 near-seed pairs passed on the first attempt. Preparation checks are separate from the search evaluation counts in the table.

The second verified G design came from start 19. The best independent H search result measured 86.082408 cm² in guarded evaluation and was inconclusive near closure. Seven candidates ranked ahead of the G winner were also inconclusive near closure. Across both families, the 23 rejected independent checks were all inconclusive in the 522-state screen. There were zero confirmed crossings and zero unexpected contacts in those checks. All selected designs passed both collision screens.

## Geometry and search

The control is the verified F design saved at commit `0f6fd27`. The experiment also rebuilt the separately verified E design that used 1,003.457231 cm² of sheet. Its common left length is repeated four times when transferring it. Independent replay used the saved full-precision parameters for both.

Both families optimize all eight boundary lengths and the common base angle. Coordinates are zero-based mesh `(row, column)`, measured from the corner shared by the bottom and left boundaries. Each vertex has two input sectors in the engine's alpha, beta order.

| Boundary | Physical vertices | Engine entries | Enabled in |
|---|---|---|---|
| Bottom | (0,1), (0,2), (0,3) | `angles_bottom[:, column - 1]` | G and H |
| Left | (1,0), (2,0), (3,0) | `angles_left[:, row]` | H |

The offset of each input sector from its Miura reference is bounded to ±15°. The historical adjustment maps to the two offsets at (0,2), with values δ + s and δ − s. Prescribed corner inputs use their Miura references, and the engine marches to the opposite corner. Incompatible meshes are rejected on the prescribed branch. The saved controls and asymmetric test cases agreed exactly when lifted between families at 0°, 90°, 179.91773°, and 180°, including the material area and footprint.

A 16-point broad pilot used scrambled Sobol seed 73172. The main search used seed 73171 and 64 starts per family. Each of the first two blocks of 16 came from one verified seed, including its exact parameters. Other points in these blocks perturb each length by up to 0.6 cm, the base angle by up to 2°, and each offset by up to 0.75° or 2°, clipped to its bounds. The final 32 draws cover the full box. Each draw shares its lengths, base angle and bottom offsets across G and H. On failure, both start vectors step from their corresponding verified seed along the same fraction of the sampled displacement. The tried fractions were 1, 1/2, 1/4, 1/8, 1/16, and 0. The pilot, original draws, and failed geometry attempts are recorded separately from the SLSQP counts.

The objective was the enclosing XY rectangle at exactly 180° in the fixed last-panel frame. Search used the established SLSQP settings and relative 5 × 10⁻⁶ solve guard. Acceptance used the original 1,048.379401448461 cm² cap, 40 × 30 cm spans over 85°–95°, and measured panel limits. Finalists were checked on 401 deployment states, 19 geometry states, and the 361- and 522-state collision screens. Coverage is the minimum union of projected panels clipped to the 40 × 30 cm target held fixed after centering at 90°.

These results describe the tested search over bounded boundary-angle changes on one folding branch and sampled zero-thickness states.

## Reproduce

```sh
conda run -n origami python -m pytest -q tests/studies/rffqm_modes/test_rffqm_boundary_angles.py
conda run --no-capture-output -n origami python -m folding_demo.rffqm_boundary_angles --workers 6
conda run -n origami python -m pytest -q
```

[Full-precision results](../outputs/rffqm_boundary_angles/summary.csv) · [Per-start results](../outputs/rffqm_boundary_angles/per_start.csv) · [Verification and source revision](../outputs/rffqm_boundary_angles/verification.json) · [Reproduction command](../outputs/rffqm_boundary_angles/reproduce.txt)

All four focused tests and all 171 tests in the full suite passed, including the pinned-engine checksum check.
