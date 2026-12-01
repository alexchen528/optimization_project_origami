# Fixed stowage boxes for 4×6 modes A and T2

**T2's endpoint footprint advantage did not carry over to the sampled stopping window.** A verified with a **95.224067 cm²** fixed XY footprint and **3.980666 cm** height. T2 remained unresolved under the 4 cm cap. Its shortest verified fallback was **10.483929 cm** tall and had a **141.132252 cm²** fixed XY footprint.

| Mode and design | Footprint at 180° (cm²) | Fixed box X × Y × Z (cm) | Fixed XY area (cm²) | Height margin (cm) |
|---|---:|---:|---:|---:|
| A saved | 75.717462 | 13.6993 × 5.9563 × 6.5333 | 81.596430 | −2.533304 |
| A redesigned | 94.725095 | 15.7677 × 6.0392 × 3.9807 | 95.224067 | +0.019334 |
| T2 saved | 69.566266 | 12.5407 × 11.2539 × 10.4852 | 141.132796 | −6.485231 |
| T2 height fallback | 69.565752 | 12.5407 × 11.2539 × 10.4839 | 141.132252 | −6.483929 |

![X, Y and Z dimensions of saved designs, the redesigned A and the shortest verified T2](../outputs/rffqm_stowage_study/stowage_dimensions.png)

## Replay of the 50% coverage winners

The source archive is pinned to commit `fbbc0da56a9a2edcee43780d4dce31bb13ba2346`. The replay rebuilt the exact endpoint designs and verified their original deployment and collision requirements. A reproduced **75.717462 cm²** at 180° and T2 reproduced **69.566266 cm²**. The saved pattern ranking reverses when the enclosure must accommodate the whole sampled stopping window. [Alternate-mode follow-up](RFFQM-Alternate-Feasibility.md)

| Input | A at that stop, X × Y × Z (cm) | T2 at that stop, X × Y × Z (cm) |
|---:|---:|---:|
| 177° | 13.6160 × 5.9186 × 6.5333 | 12.5019 × 11.2539 × 5.2383 |
| 178° | 13.4119 × 5.7628 × 4.3871 | 12.4516 × 11.1768 × 3.5486 |
| 179° | 13.3458 × 5.6960 × 2.2032 | 12.4430 × 11.1400 × 1.8903 |
| 180° | 13.3236 × 5.6829 × 0.0000 | 12.4403 × 5.5920 × 0.0000 |
| **Fixed box** | **13.6993 × 5.9563 × 6.5333** | **12.5407 × 11.2539 × 10.4852** |

A's fixed XY area was 81.596430 cm² and its signed height margin was −2.533304 cm. T2 required 141.132796 cm² and had a height margin of −6.485231 cm. T2's upper Z bound came from vertex 28 on panel 18 at 177°. Its lower bound came from vertex 4 on panels 3 and 4 at 179.99°. These opposite displacements make the fixed height much larger than its largest single-stop height of 5.313894 cm. The four initial angles alone would have measured 5.337304 cm. Panel and vertex indices are zero-based in row-major order. The comparison CSV and verification archive include all six signed box faces and their extremum sources.

## Redesign and fallback

Both searches spent exactly 7,200 geometry evaluations. The dense checks added 177.02°, 177.08°, and 177.22° to A's solve grid and 179.86°, 179.98°, and 179.99° to T2's. All three capped A witnesses came from one warm-start lineage. The independent perturbations produced no capped witnesses, so they did not independently reproduce the ranking.

T2's closest capped candidate had a 4.000615 cm box and missed deployed width by 0.011964 cm. With the height cap lifted, deterministic length scaling brought both near-threshold candidates into the original span limits. The standard screen then found crossings between panels 10 and 21 at 172° in both candidates. The two scaling checks are outside the 4,800-evaluation T2 height search. Three other lower-height T2 candidates from that search crossed between panels 0 and 18 at 179.5°. Those crossings appeared in the final fallback round, after the budget was spent. Neither capped search used collision-repair evaluations.

| Signed margin against the original limit | A redesign | T2 fallback |
|---|---:|---:|
| Box height (cm) | +0.019334 | −6.483929 |
| Deployed width (cm) | +1.584187 | +1.586809 |
| Deployed length (cm) | +0.021088 | +1.277932 |
| Worst coverage (percentage points) | +0.06669 | +3.10007 |
| Sheet area (cm²) | +43.982065 | +104.469783 |
| Nearest panel edge limit (cm) | +0.387425 | +0.227971 |
| Nearest panel corner limit (°) | +1.19145 | +0.58281 |

The table gives each limiting panel set and the activation of its box face. The archive also records the vertex and ties. A's upper Z face is the anchor plane throughout the window.

| Box face | A redesign | T2 height fallback |
|---|---|---|
| X minimum | Panels 18, 19 at 177° | Panels 18, 19 at 177° |
| X maximum | Panel 5 at 177° | Panels 3, 4 at 180° |
| Y minimum | Panels 14, 15, 20, 21 at 177° | Panel 0 at 177° |
| Y maximum | Panels 10, 11, 16, 17 at 180° | Anchor panel 23 throughout |
| Z minimum | Panel 0 at 177° | Panels 3, 4 at 179.99° |
| Z maximum | Anchor panel 23 throughout | Panel 18 at 177° |

Precision escalation resolved the flagged pairs for both selected designs. The 245 additional stowage collision states outside the original grids had no flags for either selected design. The redesign and fallback results describe the bounded searches and sampled ideal zero-thickness folds.

## Box, search, and verification

A single coordinate system is fixed to the last panel. The lower and upper box faces are the coordinate minima and maxima over every panel vertex and every sampled activation. Planar panel interiors lie inside their vertex extrema. The objective is the product of the combined X and Y spans, including empty space. The height is the combined Z span. The illustrative 4 cm cap from the earlier enclosure study applies to that height. [Earlier enclosure redesign](Enclosure-Redesign-Study.md)

Both signed modes preserve the 50% worst sampled coverage floor on the existing 40 × 30 cm target, the minimum 40 × 30 cm deployed spans over 85°–95°, the exact 1,048.379401448461 cm² sheet cap, 5–20 cm panel edges, and 30°–80° acute-equivalent panel corners. SLSQP starts with stowage angles 177°, 178°, 179°, and 180°. The existing guard yields a 3.99998 cm solve cap. The independent stowage replay samples all 301 stops at 0.01° spacing and applies the original 4 cm cap. It adds observed off-grid bound extrema to the following solve, with a model-length threshold of `1e-9` for roundoff-level differences. The last stage records any remaining refinements and ranks finalists using the measured dense box.

The planned matched budget is 7,200 geometry evaluations per mode, split as 3,600, 1,800, and 1,800. All calls to either the ordinary or collision-repair objective count against that same allowance, including failed and finite-difference evaluations. The starts include the saved endpoint winners, other previously verified 50%-eligible seeds, numerical leaders from earlier rounds, and distinct Sobol perturbations. The seed starts at 795681 with deterministic offsets for mode and round. Short solves are replenished within 96 attempted starts per round. If a mode has no verified capped design, a separate budget of 4,800 evaluations minimizes fixed-box height while keeping the other physical limits. The fallback also verifies the lowest archived seed as a witness when possible.

Every accepted design passes the 401-state deployment replay, 301-state stowage measurements, 19-state geometry validation, both established 361- and 522-state collision grids, and additional stowage collision samples outside those grids. The existing precision escalation handles ambiguous geometry and collisions. The search may add sampled separating-axis constraints for confirmed crossings between pairs with no common mesh vertex. Final verification retains the existing tolerances and exact-endpoint stacking convention.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_stowage_study --workers 8 --evaluations 7200 --fallback-evaluations 4800 --output-dir outputs/rffqm_stowage_study
conda run -n origami python -m pytest -q tests/studies/stowage/test_rffqm_stowage_study.py tests/studies/rffqm_modes/test_rffqm_alternate_followup.py tests/studies/stowage/test_enclosure_redesign_study.py tests/studies/rffqm_modes/test_rffqm_precision_followup.py
conda run -n origami python -m pytest -q
```

[Comparison CSV](../outputs/rffqm_stowage_study/comparison.csv) · [Stowage dimensions](../outputs/rffqm_stowage_study/stowage_dimensions.png) · [Full-precision verification](../outputs/rffqm_stowage_study/verification.json.gz) · [Saved command](../outputs/rffqm_stowage_study/reproduce.txt)

All 18 focused tests and all 196 tests in the full suite passed.
