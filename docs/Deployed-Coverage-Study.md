# Deployed target coverage at 44.25 × 30 cm

The coverage study compares the two 4×4 Miura families at the original
1048.379401448461 cm² cap, the full-precision first compact recovery cap
1048.7845510863458 cm², and 1075 cm². It reads the committed width–material
report and compact recovery CSV and records their hashes. All cases keep
the 44.25 cm width and 30 cm length requirements over sampled activation
from 85° to 95°. Folded footprint continues to be the enclosing projected
rectangle at exactly 180° in the last-panel frame. The nonuniform family
uses the same single crease adjustment in [−15°, +15°].

## Measurement and search

At gamma=90°, center a 44.25 × 30 cm rectangle on the candidate's
projected bounding box in the anchor XY plane. Fix that rectangle in the
candidate's frame for all activation samples. At every activation, divide
the area of the intersection of the target and the projected panel union
by the target's 1327.5 cm² area.

The area calculation uses vertical cross-sections of the projected
quadrilaterals clipped to the rectangle. Panel vertices, edge crossings,
and crossings of the horizontal target sides partition the target into
slabs. In each slab the union length of the vertical intervals is affine.
Midpoint integration gives the polygonal area, with overlaps counted
once. The overlay draws the same nonoverlapping pieces over the target.

Use 1024 scrambled Sobol reference shapes per family, with seeds 419620
and 419621. Size the reference shapes using the span and panel floors,
then measure coverage against the fixed-size rectangle at the proposed
scale. Use up to eight ratio-quartile SLSQP starts from that ranked set.
The saved span-only winner and the nearest saved compact and bulky
solutions seed each cap. Previously verified winners and compact
candidates seed the next coverage threshold. The nonuniform pool also
includes the current uniform winner at delta=0 when available.

The initial solve includes one coverage inequality per activation on
85°, 87.5°, 90°, 92.5°, and 95°, for 272 inequalities including the
existing material, span, and panel constraints. Apply the existing
relative guard of 5×10⁻⁶ to the coverage requirement as well as spans
and cap. The target rectangle dimensions stay fixed at the original
44.25 × 30 cm. Verify against the unguarded requirements at 401 deployed
activations, followed by the 19-state geometry validation and 361-state
collision screen. If a ranked finalist's dense coverage minimum fails
off the solve grid, retry once with that angle added, starting also from
the triggering candidate. The report keeps attempted checks and signed
minima. Missing verified candidates are unresolved.

## Results

All six saved span-only controls reached their worst coverage at 95°.
The first recovered compact design covered 35.66205% for both families.
The original-cap nonuniform winner covered 37.08282%. These are 0.038
and 0.017 percentage points below the respective scratch values, and
agree at their reported precision. At the original cap the saved uniform
control covered 36.62363%. At 1075 cm², the saved controls covered
35.66423% uniform and 37.40700% nonuniform.

The table shows verified folded footprint in cm², uniform / nonuniform.

| Material cap (cm²) | 35% | 36.5% | 38% | 40% |
|---:|---:|---:|---:|---:|
| 1048.379401448461 | 457.64 / 439.60 | 457.64 / 439.60 | unresolved / unresolved | unresolved / unresolved |
| 1048.7845510863458 | 115.53 / 115.53 | 457.52 / 439.36 | unresolved / unresolved | unresolved / unresolved |
| 1075 | 115.48 / 98.11 | 118.99 / 98.11 | unresolved / 423.29 | unresolved / unresolved |

At the first recovery cap, the compact design passed the 35% requirement.
At 36.5% both searches found bulky winners, with a 3.97% nonuniform
footprint saving. At 1075 cm² both families kept compact verified designs
at 36.5%. The uniform footprint rose to 118.99 cm² and the nonuniform
winner stayed at 98.11 cm² with 37.407% coverage, saving 17.55%.
At 38% the nonuniform family found a verified bulky design at 1075 cm²
with 38.18995% coverage. The uniform search at that cap remained unresolved.
Every 40% search remained unresolved.

There were 13 verified outcomes and 11 unresolved searches across
247 SLSQP starts. All verified coverage minima were at 95°, and no
finalist triggered the off-grid retry. All 115 tests passed, including
the overlapping-projection area test. Coverage describes the geometric
projection of the ideal zero-thickness panels at the sampled states.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.deployed_coverage_study --workers 3
conda run --no-capture-output -n origami python -m pytest -q
```

See [summary CSV](../outputs/deployed_coverage_study/summary.csv),
[saved-design audit](../outputs/deployed_coverage_study/span_only_audit.csv),
[verification report](../outputs/deployed_coverage_study/report.json),
[footprint plot](../outputs/deployed_coverage_study/coverage_footprint.png),
and [same-scale target overlay](../outputs/deployed_coverage_study/target_overlay.png).
