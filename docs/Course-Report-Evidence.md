# Course report evidence index

## Final numerical review (December 11)

Start with the [final numerical review](Final-Numerical-Review.md) for the new
fixed-triple one-angle mechanism, strict physical-feasibility repairs, precision
support for uniform/one-angle/G, retained raw collision flags and regression
controls. It identifies the full-precision inputs and current experiment paths.
The full suite now passes 226 tests. Historical archives remain unchanged.

- [Ablation CSV](../outputs/final_numerical_review/study_v2/delta_sweep.csv),
  [vector mechanism plot](../outputs/final_numerical_review/study_v2/one_angle_mechanism.pdf),
  [analysis](../outputs/final_numerical_review/study_v2/analysis.json).
- [Strict witness comparison](../outputs/final_numerical_review/study_v2/strict_comparison.csv)
  and [full review/verification](../outputs/final_numerical_review/study_v2/review.json.gz).
- [Scalar constraint brackets](../outputs/final_numerical_review/limits/limits.json).

## Fresh consolidated replay

The [final synthesis](Final-Synthesis.md) answers the central question across
geometry freedom, deployment coverage, and stopping tolerance. The
[registry](../folding_demo/studies/consolidation/design_registry.json) pins eleven
distinct designs, their archive selectors/revisions/hashes, requirements, search
provenance, and reused roles. The original study archives below remain historical
evidence; the current consolidated measurements are in the
[results table](../outputs/final_numerical_review/consolidated_replay_v2/results.csv),
[coverage benchmarks](../outputs/final_numerical_review/consolidated_replay_v2/coverage_benchmarks.csv),
[stopping benchmarks](../outputs/final_numerical_review/consolidated_replay_v2/stopping.csv), and
[verification report](../outputs/final_numerical_review/consolidated_replay_v2/verification_report.md).
The [raw differences](../outputs/final_numerical_review/consolidated_replay_v2/discrepancies.csv) compare
identical protocols; [reconciliation](../outputs/final_numerical_review/consolidated_replay_v2/reconciliation.csv)
records changed designs, sampling, benchmarks, and effort accounting.

The expanded bottom-angle milestone is **86.060878665 cm²**, a
**25.42157932%** saving against the audited uniform. The later general-boundary
best verified design found is **85.565846962 cm²**, a **25.85056265%** saving.
These are distinct saved designs under compatible requirements and different
search effort. [Geometry figure](../outputs/final_numerical_review/consolidated_replay_v2/figure_1_geometry.png)

The original saved T2 height **10.485231148 cm** on the 0.01° engine grid becomes
**10.747609101 cm** after extrema refinement. The T2 fallback similarly becomes
**10.747579836 cm**. Both remain outside the 4 cm input-window cap. The later
local-control and sensitivity conclusions use the refined convention.
[Stopping figure](../outputs/final_numerical_review/consolidated_replay_v2/figure_3_stopping.png)

Rebuild into a fresh directory in the documented environment:

```sh
conda run --no-capture-output -n origami python -m folding_demo.studies.consolidation.replay --workers 4 --output-dir "$(mktemp -d)/replay"
```

Every CSV and figure is generated from the serialized replay, which records the
actual sample states, original/guarded configurations, margins, precision and
collision outcomes, implementation hashes, and runtime. No optimization or
historical verification-cache reuse is involved.
The historical [validation record](Consolidation-Validation.json) records 213 passing
tests, successful required checks, zero unresolved discrepancies, and byte-identical
historical archives and pre-existing user files.

## Common conventions

Footprint is the area of the axis-aligned enclosing XY rectangle in the last-panel frame. The endpoint studies measure it at exactly 180°. A stowage study takes each face of one fixed rectangle or box over the whole sampled stop interval. The headline comparisons below require deployed spans of at least 40 × 30 cm in the same frame. Where a coverage floor applies, a fixed 40 × 30 cm target is registered at the 90° state and coverage is the clipped projected-panel union divided by the target area. The panel checks include 5–20 cm edges and 30°–80° acute-equivalent corners.

## Collision scope

The screen allows contact confined to an original shared crease or vertex.
Interior crossings and positive-area coplanar overlaps before closure reject
a finalist. Coplanar stacking is allowed at exactly 180°. Unexpected point
and edge contacts are recorded separately. The screen rechecks ambiguous
pairs across tolerances and at nearby activations. For the RFFQM comparisons,
independent 55/85-digit checks must affirmatively clear ambiguous contacts,
including the earlier uniform, one-angle and G families. Confirmed crossings
and unexpected contacts remain rejections; both precisions and nearby probes
must agree. The original float64 classifications are preserved.
Unresolved flags remain in the evidence. These checks describe sampled rigid,
zero-thickness motion. [Collision protocol](Sampled-Collision-Screen.md) ·
[Precision rechecks](RFFQM-Boundary-Followup.md#replaying-the-saved-evidence)

One rejected 4×6 T2 candidate crossed between panels **4 and 22 at 179.931°**.
The smaller-area search candidate was excluded from the comparison. The
accepted 4×6 T2 design in the matched 50% comparison passed the sampled path
checks. [Crossing and accepted comparison](RFFQM-Alternate-Feasibility.md#repair-and-confirmation-results) ·
[Full-precision witnesses](../outputs/rffqm_alternate_followup/verification.json.gz)

## 4×4 uniform baseline and one-angle adjustment

**Claim.** At the tight material cap and 85°–95° activation window, one adjustable angle reduced the verified endpoint footprint by **15.13704877%**. The uniform result was **115.39648853 cm²** and the adjusted result was **97.92886578 cm²**. Their sheets used **1048.37383029 cm²** and **1046.31205805 cm²** respectively.

**Benchmark.** The cap was **1048.379401448461 cm²**. The requirement was deployed spans, with no coverage floor. The window case permitted a ±15° adjustment and the winner used +11.23135476°. Nominal 90° results with the ±5° adjustment were 109.77845949 versus 104.83746431 cm² at the tight cap and 109.77850721 versus 103.56969510 cm² at 1600 cm².

**Verification.** The main pair passed the 401 deployment states, the 19 geometry states, and 361 standard plus 522 near-closure collision states. The audit retained normalized numerical tolerance on panel margins. Each main family used 66 starts. Historical rechecks and inconclusive flags for rejected candidates remain in the audit evidence.

**Source commit.** `ae1bc8821480da68a80178f126e681bc8fd56a1c`. [Audit report](Final-Baseline-Audit.md) · [Full-precision rows, `window_tight`](../outputs/final_baseline_audit/summary.csv) · [Verification](../outputs/final_baseline_audit/verification.json) · [Command](../outputs/final_baseline_audit/reproduce.txt)

[Flat crease patterns](../outputs/final_baseline_audit/flat_crease_top_view.svg)

## 4×4 deployment coverage reversal

**Claim.** Under matched effort, historical mode A led alternate mode B2 at 45% coverage, and B2 led at 50%.

| Coverage floor | Mode A endpoint footprint (cm²) | Mode B2 endpoint footprint (cm²) |
|---|---:|---:|
| 45% | 91.14728410 | 91.96293414 |
| 50% | 97.70088597 | 91.96293414 |

**Benchmark.** Both floors used the shared 40 × 30 cm deployed spans and target, the 85°–95° input window, and a sheet cap of **1048.379401448461 cm²**. The signed modes had 8,000 geometry evaluations each per floor. B2's verified 50% design covered 53.08952223% and served at both floors.

**Verification.** The matched rerun screened finalists on 401 deployment states, 19 geometry states, and 361 plus 522 collision states, with independent precision escalation. Independent A starts found smaller 45% packages, and an independent B2 start found the smaller 50% package. The B2 design was carried into the 45% comparison. The experiment measures the reversal at those tested floors.

**Source commit.** `9cd3626942ba4f8e981a234bafdb4ffdd71acb5a`. [Matched transfer audit](RFFQM-Layout-Transfer.md) · [4×4 rows](../outputs/rffqm_layout_transfer/summary.csv) · [Full-precision verification](../outputs/rffqm_layout_transfer/verification.json.gz) · [Command](../outputs/rffqm_layout_transfer/reproduce.txt)

## Matched 4×6 comparison at 50% coverage

**Claim.** Alternate mode T2 reduced the verified endpoint footprint by **8.12388033%**. Mode A used **75.71746154 cm²** and T2 used **69.56626557 cm²**. Their worst sampled coverages were 50.04258206% and 53.10017839% respectively.

**Benchmark.** Both designs met 50% coverage of the shared target, the 40 × 30 cm minimum spans over 85°–95°, and the **1048.379401448461 cm²** cap. The final confirmation used 3,600 geometry evaluations per mode, following the feasibility and targeted-repair searches.

**Verification.** The comparison used the same 401 deployment, 19 geometry, 361 standard collision, and 522 near-closure collision states with independent precision escalation. An independent Sobol start found the compact repaired T2 design and the matched warm start verified it again. The result concerns the available searched designs.

**Source commit.** `fbbc0da56a9a2edcee43780d4dce31bb13ba2346`. [Alternate-mode report](RFFQM-Alternate-Feasibility.md) · [Per-mode values](../outputs/rffqm_alternate_followup/per_mode.csv) · [Per-stage budgets](../outputs/rffqm_alternate_followup/per_stage.csv) · [Verification](../outputs/rffqm_alternate_followup/verification.json.gz) · [Command](../outputs/rffqm_alternate_followup/reproduce.txt)

## Original-input and perimeter-control stowage

**Original-input claim.** With a common 177°–180° engine window and 0.01° spacing, the saved A and T2 endpoint winners required fixed XY areas of **81.59642989** and **141.13279637 cm²** and heights of **6.53330372** and **10.48523115 cm**. After 7,200 matched evaluations per mode, A verified at **95.22406748 cm²** and **3.98066592 cm** high. T2 stayed unresolved under the 4 cm cap. Its 4,800-evaluation height fallback verified **141.13225237 cm²** and **10.48392910 cm** high.

**Perimeter-control claim.** At a 0°–3° unsigned local stopping allowance, the leading A box uses hinges 4–11 or 25–32 and measures **75.82822491 cm²**, **1.18736432 cm** high. The leading T2 box uses 21–22 or 26–27 and measures **69.56575216 cm²**, **0.29169224 cm** high. Its area saving is **8.25876217%**. The leading boxes come from the saved A and the T2 height fallback patterns.

**Benchmark and verification.** Both retained the 4×6 matched deployment benchmark of 50% coverage, 40 × 30 cm minimum deployed spans over 85°–95°, the **1048.379401448461 cm²** material cap, and the 4 cm fixed-box height limit. The stop convention changes. The perimeter sweep maps local residual to the engine activation using signed half-angle factors, measured panel normals, and exact closure. Both comparisons use the 401, 19, 361, and 522 base grids and additional sampled stowage collision states. The local study further screened the passing prefixes of the 4 cm brackets for the leaders. Perimeter endpoints are geometric candidates for mounting.

**Original-input source commit.** `fa54baee437c216fec37cd896f30a0fa9362dcfc`. [Fixed stowage study](RFFQM-Stowage-Study.md) · [Comparison](../outputs/rffqm_stowage_study/comparison.csv) · [Verification](../outputs/rffqm_stowage_study/verification.json.gz) · [Command](../outputs/rffqm_stowage_study/reproduce.txt)

**Perimeter-control source commit.** `e3f78d2835baee9ab729873586f189e46d907cb9`. [Local stop study](RFFQM-Local-Stop-Control.md) · [Comparison](../outputs/rffqm_stop_control/comparison.csv) · [Verification](../outputs/rffqm_stop_control/verification.json.gz) · [Command](../outputs/rffqm_stop_control/reproduce.txt)

**Sensitivity follow-up.** The final audit reuses those four designs and adds an illustrative engine shortfall ε to each mapped 3° allowance. [Final stopping-tolerance audit](RFFQM-Final-Stop-Audit.md) · [Results](../outputs/rffqm_stop_sensitivity/results.csv) · [Verification](../outputs/rffqm_stop_sensitivity/verification.json.gz) · [Command](../outputs/rffqm_stop_sensitivity/reproduce.txt)

## Supporting studies

- [Uniform baseline](Uniform-Miura-Baseline.md),
  [one-angle milestone](Nonuniform-Miura-Milestone.md),
  [matched-budget benchmark](Matched-Budget-Benchmark.md),
  [material budgets](Material-Budget-Sweep.md), and
  [deployment windows](Deployment-Window-Study.md).
- [Panel layout](Panel-Layout-Sweep.md),
  [layout verification](Layout-Verification.md),
  [width and material](Width-Material-Study.md),
  [deployed coverage](Deployed-Coverage-Study.md),
  [compactness and coverage](Compactness-Coverage-Study.md),
  [layout and coverage](Layout-Coverage-Study.md),
  [minimum material](Material-Threshold-Study.md), and
  [constraint sensitivity](Constraint-Sensitivity-Study.md).
- [RFFQM design space](RFFQM-Design-Space.md),
  [boundary lengths](RFFQM-Boundary-Lengths.md),
  [boundary angles](RFFQM-Boundary-Angles.md),
  [general boundary](RFFQM-General-Boundary.md), and
  [folding modes and coverage](RFFQM-Mode-Coverage.md).
- [Near closure](Near-Closure-Study.md),
  [enclosure redesign](Enclosure-Redesign-Study.md),
  [4×4 near-closure transfer](Near-Closure-Transfer-Study.md), and
  [crease control](Crease-Control-Study.md).
