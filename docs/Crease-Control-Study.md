# Which crease should control near closure?

| Saved design | Controlled crease IDs | Multiplier magnitude | Equivalent original input | Worst height (cm) | Signed 4 cm margin (cm) | Footprint at 180° (cm²) |
|---|---|---:|---:|---:|---:|---:|
| 4×6 uniform | Original 7–8 | 1.000000 | 177.000° | 3.137 | +0.863 | 90.94 |
| 4×6 uniform | Best 8–15 (I), 1–8 (B), and 18 ties | 0.533263 | 178.400° | 1.675 | +2.325 | 90.94 |
| 4×6 original adjustment | Original 7–8 | 1.000000 | 177.000° | 4.979 | **−0.979** | 83.34 |
| 4×6 original adjustment | Best 9–16, 16–23 (I) and 2–9, 23–30 (B) | 0.173647 | 179.479° | **0.873** | **+3.127** | **83.34** |
| 4×6 enclosure redesign | Original 7–8 | 1.000000 | 177.000° | 3.99998 | +0.00002 | 85.37 |
| 4×6 enclosure redesign | Best 9–16, 16–23 (I) and 2–9, 23–30 (B) | 0.221546 | 179.335° | 0.890 | +3.110 | 85.37 |
| 4×4 original adjustment | Original 5–6 | 1.000000 | 177.000° | 4.847 | **−0.847** | 98.39 |
| 4×4 original adjustment | Best 7–12, 12–17 (I) and 2–7, 17–22 (B) | 0.173648 | 179.479° | 0.851 | +3.149 | 98.39 |

**Yes.** At a 3° local shortfall on any one of its four slowest hinges,
the original compact 4×6 design stays below 4 cm and retains its
**83.3381 cm²** endpoint footprint. At its worst sampled stop it measures
**16.9267 × 4.9277 cm** in the anchor XY plane and **0.87336 cm** in
height, consistent with the preliminary 0.87 cm estimate. With the
original input, the enclosure redesign measures **17.5685 × 4.9739 cm**
in XY and **3.99998 cm** in height at its worst stop. Its fully folded
footprint is **2.0321 cm² larger**. The worst height in every table row
occurred at the 3° end of the sampled allowance.

I denotes a hinge with both endpoints in the sheet interior. B denotes
a hinge with an endpoint on the sheet perimeter. Both are shared by two
panels. The two best choices tie in each design, so they share a table row.
[All crease positions and ties](../outputs/crease_control_study/crease_measurements.csv)

![Package height versus shortfall at the original and best alternate controlled hinges](../outputs/crease_control_study/height_vs_local_shortfall.png)

## What the angle control changes

On the prescribed folding branch, the flat-sector multipliers relate
signed half-angle tangents. For a controlled hinge with unsigned
remaining rotation `r`, the original-input shortfall is
`s = 2 atan(|k| tan(r/2))` and the original engine activation is
`γ = π − s`. The mapping increases strictly with `r` for each nonzero
multiplier. At fixed `r`, a smaller `|k|` gives a smaller `s` and a
state closer to full closure. Height decreased toward closure on all four
original-input sweeps, so the smallest multiplier group also gave the
shortest package under the common local error allowance.
[Fold-angle derivation and convention](Near-Closure-Study.md)

The original compact 4×6 has a 3° allowance at the selected hinge but
only **0.52106°** of equivalent original-input shortfall. The original
input 7–8 reaches the perimeter at vertex 7 on the column-0 side.
The equally slow alternatives on column 2 reach the row-0 and row-4
edges at vertices 2 and 30. Their tied companions 9–16 and 16–23
have both endpoints internal to the pattern. This gives two perimeter
locations to consider for control or measurement. Physical access to
either endpoint depends on the folded assembly. The 4×4 transfer has the same split between two
interior and two boundary-ended hinges in column 2.

The 4 cm crossings give a second comparison. In uniform 4×6, the
crossing is at 176.17003° original activation, corresponding to **3.830°**
of remaining rotation on the input or **7.175°** on its best alternative.
In original compact 4×6, the crossing is at 177.59867°, corresponding to
**2.401°** on the input or **13.764°** on the alternative. For the enclosure
redesign the figures are **3.000015°** and **13.482°** at 176.99998°.
For the 4×4 transfer they are **2.467°** and **14.137°** at 177.53306°.
These values are the local angles measured at the bracketed height
crossings in the original-input replay. The common comparison budget
remains 3°. The CSV also gives width and length at the worst stop for every
choice. [Control comparison CSV](../outputs/crease_control_study/summary.csv)

## Rebuild and verification

The original designs are the verified 1100 cm²
`minimize_footprint_at_38_percent` winners from layout-study revision
`72524b1c9930aeab80d8da2d3d6ada8ce98e63c0`. The redesigned case uses
the one-adjustment 4×6 enclosure winner at revision
`905dc07b730c4c19f1f69e6b0df6de7743241fba`. The runner checks the source
files against their revisions, loads the full-precision parameters, and
reproduces each saved sheet area and endpoint footprint. The last-panel
frame is retained at row 3 and column 5 for 4×6 or column 3 for 4×4.
[Layout coverage study](Layout-Coverage-Study.md) · [Enclosure redesign](Enclosure-Redesign-Study.md) · [4×4 transfer](Near-Closure-Transfer-Study.md)

For each of the **138 interior hinges**, the runner first measures
panel-normal residuals on the existing 290-state 170°–180° grid. Every
residual decreased strictly on the grid. The monotone multiplier map on
this branch and the measured ordering support a unique state for each
tested local angle. The 11 multiplier groups use a relative tie tolerance
of `1e−10`. Each group gets a 301-state replay at 0.01° intervals from
0° to 3° of local shortfall. Exact closure is evaluated at 180°.

For each group and every replay state, a separate Brent root inverts
the representative hinge's measured residual using its measured grid
bracket. The largest difference between mapped and rooted original
activation was **2.43 × 10⁻¹¹°**. At 3°, independent roots for all individual
hinges agreed within **2.80 × 10⁻¹²°**. Checking all tied hinges directly
at the mapped states gave a largest panel-normal residual error of
**2.67 × 10⁻¹³°**. The root tolerance was `1e−10°` and the geometry
tolerance was dimensionless `1e−10`. All four designs passed the 19-state
geometry check, and each new folded state passed rigidity and planarity.

The full repository suite passed with **147 tests**. The new tests check
the inverse mapping, grouping of positive and negative multipliers,
perimeter endpoints, and independent measured inversion for both layouts.
The exported height figure was inspected.

## Reproduce

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.crease_control_study
conda run --no-capture-output -n origami python -m pytest -q
```

[All multiplier groups](../outputs/crease_control_study/crease_groups.csv) ·
[Local-angle replay](../outputs/crease_control_study/angle_sweep.csv) ·
[Parameters, source hashes, and verification](../outputs/crease_control_study/report.json) ·
[Run command](../outputs/crease_control_study/reproduce.txt)

This kinematic result assumes an ideal angle constraint on the selected
hinge and the same sampled zero-thickness folding path. Physical mounting,
torque, and clearances are outside the study.
