# Final 4×4 baseline audit

| Case | Family | Prior footprint (cm²) | Audited footprint (cm²) | Actual sheet (cm²) | Selected `(a, b, alpha, delta)` | Signed margins `(width, length, sheet)` | Verification |
|---|---|---:|---:|---:|---|---|---|
| Nominal, 1600 cm² | Uniform | 109.94711 | 109.77851 | 981.36519 | (0.500000, 1.999999, 37.832383°, 0°) | (+5.063384, +0.00013759, +618.634812) | Both screens passed |
| Nominal, 1600 cm² | One adjustment | 103.56919 | 103.56970 | 1135.04018 | (0.514479, 1.426520, 69.398417°, +5°) | (+11.386427, +0.00012492, +464.959819) | Both screens passed |
| Nominal, 1048.3794 cm² | Uniform | 109.94710 | 109.77846 | 981.36472 | (0.500000, 2.000000, 37.832340°, 0°) | (+5.063386, +0.00012358, +67.014678) | Both screens passed |
| Nominal, 1048.3794 cm² | One adjustment | 104.83656 | 104.83746 | 1048.37401 | (0.518693, 1.349013, 64.704308°, +5°) | (+5.703238, +0.00012298, +0.005391) | Both screens passed |
| 85°–95°, 1048.3794 cm² | Uniform | 115.39673 | **115.39649** | **1048.37383** | (0.500000, 1.790635, 47.041287°, 0°) | (+3.886165, +0.00012312, +0.005571) | Both screens passed |
| 85°–95°, 1048.3794 cm² | One adjustment | 97.92888 | **97.92887** | **1046.31206** | (0.528259, 1.223589, 68.768703°, +11.231355°) | (+2.280992, +0.00013214, +2.067343) | Both screens passed |

The **15.14% headline holds**. The audited saving is 15.13705%, a change
of −0.00016 percentage points from the panel-layout sweep's 15.13721%.
The nominal savings are **5.65576%** at 1600 cm² and **4.50088%** at the
tight cap, down from 5.80090% and 4.64818%, respectively. These percentages
use the independently verified pairs. `a` and `b` use repository length
units (10 cm per unit). The table reports signed margins in cm, cm, and cm²
against the original thresholds. The tight cap is
**1048.379401448461 cm²**. Full precision and panel margins are in the
machine-readable outputs. The main adjustable winner has a raw upper
corner margin of −0.00005730° within the existing normalized tolerance.

## What changed

The nominal uniform baseline improved by about **0.169 cm²** at both caps.
The search recovered the alternative branch near `a=0.5`, `b=2.0`, and
`alpha=37.8324°`, which uses about **981.36 cm²** of sheet in either case.
The independent targeted starts verified **109.778509 cm²** at both caps,
within 0.00005 cm² of the selected uniform designs. Across 85°–95°, that
start reached **115.396724 cm²**, within 0.00024 cm² of the audited uniform
winner. All three reproduce the supplied cross-checks to two decimals.
The nominal percentage changes come mainly from the stronger uniform
baseline. Both adjustable nominal footprints stayed within 0.001 cm² of
their prior values while meeting the original span and sheet thresholds.

The best accepted points came from Sobol starts **10 and 47** for loose
nominal, **11 and 52** for tight nominal, and **46 and 7** for the window,
in uniform/adjustable order. The transferred uniform winner at `delta=0`
also passed both screens in every adjustable case. Each family ran 66
starts per case. The respective uniform/adjustable local evaluation counts
were **2839/3717**, **2952/3529**, and **2755/5306**. The 396 starts used
21,098 evaluations, including 33 failed geometries, all in the window
adjustable search.

## Collision results and rejected incumbents

All 40 independent checks completed the 361-state screen without a
flag. Across the added 522-state screens, the audit found **zero confirmed
crossings or positive-area pre-closure overlaps**, **zero unexpected
contacts**, and **114 inconclusive pair checks on 22 designs**. Of the
inconclusive pairs, 106 shared an original edge and eight shared an
original vertex. The flags occurred between 179.809° and 179.993°.
Nearby probes classified the rechecked pairs as permitted shared-feature
contacts. Their original flags remain inconclusive and are preserved in
the verification details. None of the six reported winners carries one.

The exact historical loose-budget ±5° design had no flag at 179.91773°
or anywhere on the extra microgrid around that activation. Its dense
screen did flag pairs **8–12** and **9–13** at **179.908°** as inconclusive.
Both pairs share original creases, and their nearby probes returned
permitted shared-edge contacts. The reported finding at 179.91773° did
not reproduce under the repository's predicate. The two different sampled
flags on that historical design remain unresolved.

All four nominal incumbents failed the audit. The historical loose-budget
uniform design passed the physical limits and the standard screen, then
had inconclusive dense checks at 179.928°. The loose-budget adjustable
incumbent missed the original 30 cm length by **0.00002335 cm**. The tight
nominal uniform incumbent missed it by **0.00000221 cm**, and the tight
nominal adjustable incumbent exceeded its original sheet cap by
**0.00015231 cm²** and also missed length by **0.00002981 cm**. The saved
window uniform design passed. The saved window-adjustable design met the
original thresholds under the established tolerances and passed the
standard screen, then had 17 inconclusive pair checks in the dense screen.
In all, ranking skipped 16 candidates for dense ambiguity and three for
original physical thresholds before finding winners. A confirmed
collision played no role in the selection.

The shared verifier keeps the original benchmark's 361-state defaults and
the historical output files remain available at their source paths. The
audit adds evidence about the sampled ideal zero-thickness states and the
tested search starts. Continuous collision behavior remains outside the
sampled result.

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

The full repository suite passed with **151 tests**, including paired
starts, audit constraint settings, dense-grid acceptance, rejection
fall-through, and the pinned engine checksum.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.final_baseline_audit --workers 3
conda run --no-capture-output -n origami python -m pytest -q
```

[Summary CSV](../outputs/final_baseline_audit/summary.csv) ·
[Per-start outcomes](../outputs/final_baseline_audit/per_start.csv) ·
[Verification details](../outputs/final_baseline_audit/verification.json) ·
[Run command](../outputs/final_baseline_audit/reproduce.txt)
