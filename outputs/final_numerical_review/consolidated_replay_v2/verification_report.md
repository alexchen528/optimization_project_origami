# Consolidated verification and provenance

Replay commit: `945f89edcfc0ae29cb85d202e6b09ba7552f19c2`. No optimization was run. 
11 exact designs; all primary records and aliases resolved before evaluation. 
Historical collision caches were not reused. Source file hashes, selectors, parameter vectors, original and guarded configurations, implementation hashes and runtime versions are in `replay.json.gz`.

The starting user changes are recorded in `docs/Consolidation-Starting-State.json`. The replay records its own working tree separately.

## Geometry freedom

| Design | Endpoint (cm²) | Sheet (cm²) | Coverage (%) | Saving vs uniform (%) |
|---|---:|---:|---:|---:|
| Uniform | 115.396488528 | 1048.373830294 | 39.306466227 | 0.000000000 |
| One angle | 97.928865784 | 1046.312058055 | 40.063903889 | 15.137048767 |
| Bottom offsets G | 86.060878665 | 1001.047908963 | 38.665391884 | 25.421579320 |
| Later general boundary | 85.565846962 | 898.422950483 | 38.257321066 | 25.850562652 |

Uniform and one angle share 66 starts/family. G nests additional geometry freedom but uses 81,724 search evaluations; H transfers exactly the same shape. The later general-boundary best includes additional mode search and precision verification. Their different search effort prevents attributing every difference solely to the family dimension.

## Discrepancy reconciliation

- **Different design/search:** the expanded-angle milestone is 25.421579320% below uniform; the later best is 25.850562652% below it. The intervening general-boundary study tied G at 86.060845 cm² before precision follow-up validated the smaller region. These are distinct records, not conflicting measurements.
- **Changed sampling:** original T2 input-grid height and its refined height are shown below. The 0.01° input grid missed a narrow Z minimum; refinement retains the earlier upper face while finding a lower Z face. Both values are correct for their recorded grids. The height-cap failure is unchanged.

| Fixed design | Original 0.01° height (cm) | Refined input height (cm) | Difference (cm) |
|---|---:|---:|---:|
| A_saved | 6.533303722 | 6.533303722 | -0.000000000 |
| A_redesigned | 3.980665916 | 3.980665916 | -0.000000000 |
| T2_saved | 10.485231148 | 10.747609101 | +0.262377953 |
| T2_fallback | 10.483929099 | 10.747579836 | +0.263650737 |

- **Changed precision:** the original stowage verifier used an independently rebuilt high-precision flat frame when its base precision path was needed. The local-control replay normally uses the float64 marched frame. For T2 these differ by about 2–4e-9 cm in Y extent and 3–5e-8 cm² in original-grid area. Both 55- and 85-digit replays recover the historical extrema. The original-grid table follows that historical policy; the raw float64 differences remain in `discrepancies.csv`, explicitly classified rather than hidden by a larger tolerance.
- **Effort accounting:** 3,600 final confirmation evaluations per 4×6 mode are equal. Within the alternate follow-up, T2 also used 10,800 ordinary and 3,600 repair evaluations (18,000 including confirmation); A used 3,600 confirmation evaluations. Both inherited prior searches. Discovery, repair, compatibility setup, earlier transfer searches and verification are additional effort, retained by source/stage in `design_registry.json` and the archive. Equal final confirmation does not establish equal cumulative effort.
- **Different physical benchmark:** 3° engine-input shortfall admits all input states from 177° to closure. A 3° unsigned residual at the selected perimeter group maps through `2 atan(abs(k) tan(r/2))` to a different engine interval for each design. Boundary sector angles do not represent either stopping error.
- **Extra error model:** ε adds engine-input shortfall after the local mapping. For the fixed T2 fallback, the 4 cm bracket is [0.005435985566321393, 0.005435986447350943]; the XY crossover is [0.014658996582031248, 0.014659057617187499]. There is no sampled crossover with both modes under the height cap.
- **Display rounding:** 25.42%, approximately 25.85%, 8.12%, and 8.26% are rounded descriptions of separate replayed ratios. At ε=0 the perimeter box saving is 8.258762166%. `discrepancies.csv` records full-precision raw differences and scale-based tolerances.
- **Acceptance semantics:** T2 fallback is a verified height-minimization witness, but it does not satisfy a 4 cm input-window cap. Archive `passed` fields for the fallback are not reused as capped feasibility. Every stopping row recomputes height feasibility and requires collision clearance.
- **Unresolved discrepancies:** 0 unexplained measurement comparisons outside tolerance. A failing collision check or discrepancy causes a nonzero replay exit after evidence is saved.

## Verification scope

Every design is rebuilt in its fixed flat last-panel frame. The evaluator checks exact-π coplanarity and panel-sum material against polygon shoelace areas (and the analytic formula for uniform Miura). Original material, spans, panel bounds and family bounds retain their signed margins. Solve guards and original limits are stored separately.

The common protocol repeats 401 deployment samples across 85°–95°, 19 geometry samples, 361 standard collision samples and 522 near-closure samples. The original 301 input-window samples, refined local/input samples, nested ε samples and actual collision activations are saved as radians, along with tolerances. Geometry checks all four edges, both diagonals and planarity at 1e-10; normalized panel feasibility uses the historical 1e-6 tolerance. Independent 55/85-digit checks adjudicate flagged RFFQM states. Unexpected contact, confirmed crossing and unresolved flags remain distinct in the raw verification records; unresolved flags prevent acceptance.

Coverage is the minimum clipped projected-panel union of the fixed 40 × 30 cm target, centered at the 90° projected bounding rectangle. Coverage in Figure 1 is descriptive: its shared span/material benchmark has no coverage floor. `coverage_benchmarks.csv` separately evaluates required floors, including both roles of the reused B2 design. Stopping rows explicitly apply the additional 4 cm benchmark, including failures.

Collision screening changes which search results are eligible: the archived 4×6 T2 panels 4/22 crossing at 179.931° excluded a smaller candidate. The later accepted T2 is a different repaired design. Historical rejection witnesses remain at their original paths; this consolidation does not relabel rejected numerical leaders.

## Provenance and limits

The proposal and two-page course guidelines were consulted from Git revision `cb8df84182e6a993cd762cf672687804baf49656` at `docs/Optimization Final Project Proposal (1).pdf` and `docs/FinalProjectOptimization.pdf`. They specify the span/material objective and computational application/report goals. No separate professor-feedback file was found; the preserved objective clarification is in `docs/Uniform-Miura-Baseline.md`. Removed files were not restored.

These are best verified designs found within bounded, nonconvex searches. Neither a global optimum nor continuous collision freedom is established. The motion model is rigid and zero thickness; actuator placement, torque, backlash, compliance and finite-thickness clearance require a separate physical model. A physical actuator accuracy claim would need to justify the assumed relationship between local residual and added engine shortfall.

## Sources

- `miura_4x4_uniform_window`: `outputs/final_baseline_audit/verification.json`, selector `["results", {"name": "window_tight", "family": "uniform"}]`, revision `ae1bc8821480da68a80178f126e681bc8fd56a1c`, SHA-256 `f45dfa6acb510243136939460c5258755b5e439b711b629260678847446bf7fb`.
- `miura_4x4_one_angle_window`: `outputs/final_baseline_audit/verification.json`, selector `["results", {"name": "window_tight", "family": "nonuniform"}]`, revision `ae1bc8821480da68a80178f126e681bc8fd56a1c`, SHA-256 `f45dfa6acb510243136939460c5258755b5e439b711b629260678847446bf7fb`.
- `rffqm_4x4_bottom_offsets_g`: `outputs/rffqm_boundary_angles/verification.json`, selector `["families", {"family": "G"}]`, revision `96b487fe22c1a8d384a9d11c141598224d391028`, SHA-256 `b42001f1c89f66b0795659774ac9b32eb7f5a0c7d4854a16cda0564c6c0d6b0b`.
- `rffqm_4x4_general_best`: `outputs/rffqm_boundary_followup/verification.json`, selector `["modes", {"mode": "A"}, "winner"]`, revision `271f30c6b0e4476307f461861fc8f4b77eb12935`, SHA-256 `d23ec2d4472c328e378d87c79e972d39b60b930d4f5c8ed548e4ad54d1713d99`.
- `rffqm_4x4_a_45`: `outputs/rffqm_layout_transfer/verification.json.gz`, selector `["verified_by_mode", "4x4_A", {"label": "4x4_A_45_rank_1"}]`, revision `9cd3626942ba4f8e981a234bafdb4ffdd71acb5a`, SHA-256 `6d4b9c8ce4cd443bd564ff317a2eb8a4e11d15aac003a11ec1d1d316412288cb`.
- `rffqm_4x4_a_50`: `outputs/rffqm_layout_transfer/verification.json.gz`, selector `["verified_by_mode", "4x4_A", {"label": "4x4_A_50_rank_1"}]`, revision `9cd3626942ba4f8e981a234bafdb4ffdd71acb5a`, SHA-256 `6d4b9c8ce4cd443bd564ff317a2eb8a4e11d15aac003a11ec1d1d316412288cb`.
- `rffqm_4x4_b2_45_50`: `outputs/rffqm_layout_transfer/verification.json.gz`, selector `["verified_by_mode", "4x4_B2", {"label": "4x4_B2_50_rank_1"}]`, revision `9cd3626942ba4f8e981a234bafdb4ffdd71acb5a`, SHA-256 `6d4b9c8ce4cd443bd564ff317a2eb8a4e11d15aac003a11ec1d1d316412288cb`.
- `rffqm_4x6_a_endpoint`: `outputs/rffqm_alternate_followup/verification.json.gz`, selector `["verified", "A", {"label": "A_50_confirm_1"}]`, revision `fbbc0da56a9a2edcee43780d4dce31bb13ba2346`, SHA-256 `d10adb40eaa2eb6977ebbb2eea9ee05d0c4b557f4d24574f7e54e245659a41a8`.
- `rffqm_4x6_t2_endpoint`: `outputs/rffqm_alternate_followup/verification.json.gz`, selector `["verified", "T2", {"label": "T2_50_confirm_1"}]`, revision `fbbc0da56a9a2edcee43780d4dce31bb13ba2346`, SHA-256 `d10adb40eaa2eb6977ebbb2eea9ee05d0c4b557f4d24574f7e54e245659a41a8`.
- `rffqm_4x6_a_box_redesign`: `outputs/rffqm_stowage_study/verification.json.gz`, selector `["verified", "A", {"label": "A_50_box3_candidate1"}]`, revision `fa54baee437c216fec37cd896f30a0fa9362dcfc`, SHA-256 `b5f9eea3d5e47bd4c0856a7a35a6b9edd7b6117236571aa43a35a108daa9cb7c`.
- `rffqm_4x6_t2_height_fallback`: `outputs/rffqm_stowage_study/verification.json.gz`, selector `["fallback_verified", "T2", {"label": "T2_50_height2_candidate2"}]`, revision `fa54baee437c216fec37cd896f30a0fa9362dcfc`, SHA-256 `b5f9eea3d5e47bd4c0856a7a35a6b9edd7b6117236571aa43a35a108daa9cb7c`.
