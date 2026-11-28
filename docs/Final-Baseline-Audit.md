# Final 4×4 baseline audit

## Search and acceptance

All three cases minimize the anchor-frame enclosing XY rectangle at exactly
180°. The original deployed requirements are projected spans of 40 × 30 cm
at 90° for the nominal cases or across the sampled 85°–95° window for the
headline case. The nominal cases bound the one adjustable angle at ±5°.
The window case uses ±15°. Both families enforce the common panel and
parameter limits. The existing `5e-6` solve guard raises the required spans
and lowers the material cap. The original-threshold check requires
nonnegative span and sheet margins, with the existing independent
`1e-6` normalized tolerance for panel and parameter limits.

Each family and case uses 64 scrambled Sobol starts in the original
`(a, b, alpha)` parameter box, seed **78421**. The same 64 triples go
to each family and to each case. Adjustable paired starts set `delta=0`.
Both families also start at `(0.5, 2.0, 37.8324°)`, with zero adjustment
where applicable, and at their own full-precision incumbent. The audit
independently rechecks the incumbent and additional saved candidates.
An accepted uniform winner is rebuilt at zero adjustment in the adjustable
family and participates in its ranking.

The runner ranks exact distinct candidate vectors from the numerical
archives and saved candidates by footprint before independent acceptance.
It records SLSQP status and solver return separately from the chosen
archive point. Geometry evaluation counts are distinct within each start
and include failures and finite-difference probes. The JSON and CSV also
record the union of distinct parameter keys across starts. Selection
continues after any rejection.

For each accepted finalist the audit checks original spans at one or 401
deployed samples, 19 geometry states, and 361 collision states. The additional
near-closure screen checks the same 120 panel pairs at **522** states from
179.5° to exact 180°. It uses 0.001° spacing plus 21 samples at 0.000001°
spacing from 179.917720° through 179.917740°. Those include **179.91773°**.
The same tolerances, nearby rechecks, and exact-endpoint-only stacking rule
apply to both collision screens. Confirmed crossings or coplanar overlaps,
unexpected edge or point contacts, and inconclusive checks are recorded
separately. Any flag prevents finalist acceptance.
[Sampled collision conventions](Sampled-Collision-Screen.md)

The original loose-budget comparison comes from the benchmark report, the
tight nominal comparison from the material-budget sweep, and the headline
comparison from the panel-layout sweep. The audit also checks the saved
cap-16 sweep, guarded nominal, alternate uniform, and layout-follow-up
references at the matching cases. The audit records Git revisions and
hashes and reads the saved files directly at full precision.
[Benchmark](../outputs/benchmark/report.json) · [Material sweep](../outputs/material_budget_sweep/report.json) ·
[Panel-layout sweep](../outputs/layout_sweep/report.json) · [Deployment-window study](../outputs/deployment_window_study/report.json) ·
[Layout follow-up](../outputs/layout_verification/report.json)

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.final_baseline_audit --workers 3
conda run --no-capture-output -n origami python -m pytest -q
```

[Summary CSV](../outputs/final_baseline_audit/summary.csv) ·
[Per-start outcomes](../outputs/final_baseline_audit/per_start.csv) ·
[Verification details](../outputs/final_baseline_audit/verification.json) ·
[Run command](../outputs/final_baseline_audit/reproduce.txt)
