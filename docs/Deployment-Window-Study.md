# Deployment windows at the tight material cap

This experiment asks how requiring deployed dimensions across a hypothetical
activation window changes the value of the extra crease-design angle. It uses
the current 4x4 Miura mesh, branch, fixed last-panel frame, exact gamma=pi folded
rectangle objective, material measurement, panel constraints and SLSQP runner.
Gamma is the engine activation parameter; delta is the boundary sector-angle
adjustment. Neither an activation error nor a delta bound is a shared dihedral.

## Settings and implementation

Read `outputs/material_budget_sweep/report.json` without modifying it. Use its
full-precision first cap **10.48379401448461 area units**, or
**1048.379401448461 cm²**, and its five fixed starts: saved uniform solver return;
unit demo; saved alpha minus/plus 5°; and `(1.10*a,0.90*b,alpha)`.
Append delta=0 for nonuniform starts. Reuse these starts for every cell without
continuation or feasibility repair.

Four crease-design settings are uniform (three variables, delta=0) and
nonuniform (four variables) with delta bounds ±5°, ±10°, ±15°. Existing bounds
remain a,b in [0.5,2], alpha in [30°,80°], resulting panel edges in [0.5,2], and
acute-equivalent panel corners in [30°,80°]. All calculations use float64,
radians and normalized units; 1 length unit is 10 cm and 1 area unit is 100 cm².

Activation-gamma windows are centered on 90° with half-widths 0°, 3°, 5°.
Zero-width solves impose coverage only at 90°. Nonzero solves use five equally
spaced activation values, including the center and endpoints, and impose both
spans separately at each. This gives 259 / 267 inequalities: material, two per
activation sample, 128 edge and 128 corner margins. Explicit variable bounds
are additional. `UniformMiuraConfig.deployment_gammas=None` preserves existing
single-state behavior; an explicit tuple enables these sample constraints.

The common relative guard is 5e-6:

```text
solve material cap = 10.48379401448461 * (1 - 5e-6) = 10.483741595514537
solve width target = 4 * (1 + 5e-6) = 4.00002
solve length target = 3 * (1 + 5e-6) = 3.0000150000000003
```

SLSQP settings remain maxiter=200, ftol=1e-9, numerical derivative eps=1e-6;
objective normalization remains each start's initial footprint. Exact float64
cache keys preserve finite-difference probes. Geometry tolerance is 1e-10 and
normalized constraint/bound feasibility tolerance is 1e-6. The guard changes
material and span requirements only, and does not tighten panel-angle limits.
Each cell pools all numerically feasible evaluated designs from five starts,
including seeds/probes. Ranking is by area then evaluation order; origin IDs,
solver return and archive results remain separate.

`deployment_window_study.py` holds experiment settings, paired scheduling,
ranking, refinement, and export. `deployment.py` creates activation grids and
rebuilds designs for dense checks. The evaluator supplies separate sampled span
constraints. `deployment_window_plot.py` draws the scientific comparison figure.
The shared material-sweep activity helper groups repeated panel constraints.
No dependency or vendored engine changes were needed.

## Independent finalist acceptance and refinement

Rebuild each ranked candidate and evaluate its original constraints and bounds.
Require original material-cap slack to be nonnegative. Across a nonzero window,
rebuild and check geometry and both spans on 401 equally spaced activation
values; nominal uses one. Require nonnegative original signed span margins,
while also reporting the existing numerical-feasibility classification separately.
Bounds/panels retain the existing 1e-6 normalized tolerance. Preserve every raw
signed/normalized margin, worst span and its exact activation value.

Dense-pass candidates then receive the benchmark's independent evaluator,
19-state folding-path validation (including exact endpoints), and 361-state
collision screen. The screen checks all 120 pairs at every sample. Unexpected
contacts, inconclusive geometry, failures or collisions reject a candidate;
only exact gamma=pi allows zero-thickness stacking. Check the next ranked design
after any rejection. A missing winner is explicit, never filled by an unverified
archive point or a different cell's result.

If no winner remains because of an off-grid deployment violation, add the worst
violating activation angle to the solve grid and repeat the same five starts
once. Track these extra solves separately from the planned 60. Tests exercise
rejection/continuation, the worst-angle trigger, and a missing winner after the
single refinement round. This actual run needed no refinement: all first-ranked
candidates passed. No interior dense-grid minimum was missed; all selected worst
widths and lengths occurred at the upper activation endpoint (90°, 93°, or 95°).

## Observed screened results

Footprints in cm², rounded here for display:

| Design-delta setting | Nominal | Activation ±3° | Activation ±5° |
|---|---:|---:|---:|
| Uniform, delta=0 | 109.94756 | 112.51480 | 115.39654 |
| Nonuniform ±5° | 104.83748 | 108.70829 | 114.06804 |
| Nonuniform ±10° | 95.20014 | 97.73316 | 101.09064 |
| Nonuniform ±15° | 94.79357 | 96.62687 | 97.92883 |

| Setting | Own-nominal penalty at ±3° | At ±5° | Savings vs uniform at nominal / ±3° / ±5° |
|---|---:|---:|---|
| Uniform | 2.3350% | 4.9560% | 0 / 0 / 0% |
| Nonuniform ±5° | 3.6922% | 8.8046% | 4.6477 / 3.3831 / 1.1512% |
| Nonuniform ±10° | 2.6607% | 6.1875% | 13.4131 / 13.1375 / 12.3972% |
| Nonuniform ±15° | 1.9340% | 3.3075% | 13.7829 / 14.1207 / 15.1371% |

Widening delta from ±5° to ±10° and then ±15° improves every tested window.
The ±5° setting loses most of its uniform-relative advantage at the widest
activation window. The ±15° setting preserves a larger advantage while paying
a smaller own-nominal penalty. These are best outcomes from the prescribed
starts and acceptance rules, not global optima.

| Setting | Activation half-width | Material (cm²) | Chosen delta | Max acute corner | Guarded cap active? |
|---|---:|---:|---:|---:|---|
| Uniform | 0° | 1048.371980 | 0° | 58.658185° | no |
| Uniform | 3° | 1048.373999 | 0° | 54.988604° | yes |
| Uniform | 5° | 1048.373721 | 0° | 47.040831° | yes |
| Nonuniform ±5° | 0° | 1048.374533 | +5° | 69.704311° | yes |
| Nonuniform ±5° | 3° | 1048.374705 | +5° | 66.668987° | yes |
| Nonuniform ±5° | 5° | 1048.374642 | +5° | 61.785770° | yes |
| Nonuniform ±10° | 0° | 1031.205415 | +10° | 80.000057° | no |
| Nonuniform ±10° | 3° | 1048.374352 | +10° | 79.128802° | yes |
| Nonuniform ±10° | 5° | 1048.374553 | +10° | 77.084791° | yes |
| Nonuniform ±15° | 0° | 991.644158 | +11.423727° | 80.000057° | no |
| Nonuniform ±15° | 3° | 1023.454731 | +11.317962° | 80.000057° | no |
| Nonuniform ±15° | 5° | 1046.252612 | +11.233897° | 80.000057° | no |

Activity means absolute normalized margin <=1e-6, not multiplier/KKT analysis.
All winners have active worst-sample length and lower panel-edge limits.
Uniform also has active a=0.5. The ±5°/±10° settings reach their delta upper
bounds; ±15° does not. The 80° corner limit is active for nominal ±10° and all
±15° winners. Their tiny raw excess reaches **0.000057295956978°**, accepted
within the unchanged tolerance (normalized maximum violation about 7.162e-7).
This excess is visible in JSON/CSV rather than rounded away to an exact 80°.

All original sheet-cap slacks are strictly positive. Some archive probes exceed
the *guarded* cap slightly, within tolerance; all remain below the original cap.
All worst deployed widths exceed 40 cm, and all worst lengths exceed 30 cm
(about 30.000125–30.000150 cm). The JSON/CSV retain full-precision original and
guarded residuals. Guarded-cap activity is separate from original-cap slack;
uniform nominal is near the tightened cap but outside the activity threshold.

## Starts, failures and verification counts

All 60 planned starts are infeasible against guarded requirements; four are
numerically feasible on their original solve grids. This does not stop SLSQP.
Across the 60 solves there are 2,582 distinct search evaluations in total
(distinctness is counted within each solve), including two geometry failures.
Those occurred for ±10° delta, ±3° activation, unit start: a negative marched
crease length and an invalid sector arithmetic evaluation. Finite solver failure
values were returned and their parameters/reasons retained. That solve later
succeeded, at a local outcome worse than the winner.

59 solves report success. The unit start for ±15° delta / ±5° activation fails
with status 8, "Positive directional derivative for linesearch", and has no
numerically feasible candidate. The per-start record is retained. The other
four starts provide the screened winner. No infeasible seed is used as evidence
of convergence.

Best numerically feasible footprint per start (cm²); these per-start designs
are distinct from pooled screened winners:

| Setting | Activation half-width | Start 1 | Start 2 | Start 3 | Start 4 | Start 5 | Winning start |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform | 0° | 109.94756 | 343.17831 | 109.94756 | 109.94756 | 109.94756 | 3 |
| Uniform | 3° | 112.51480 | 368.86571 | 112.51483 | 112.51483 | 112.51483 | 1 |
| Uniform | 5° | 115.39654 | 385.97618 | 115.39657 | 115.39675 | 115.39674 | 1 |
| Nonuniform ±5° | 0° | 104.83749 | 297.44180 | 104.83748 | 104.83749 | 104.83750 | 3 |
| Nonuniform ±5° | 3° | 108.70829 | 339.06417 | 112.51483 | 108.70829 | 108.70829 | 5 |
| Nonuniform ±5° | 5° | 114.06815 | 364.81858 | 114.06817 | 114.06804 | 114.06810 | 4 |
| Nonuniform ±10° | 0° | 95.20014 | 95.20014 | 95.20014 | 95.20014 | 95.20014 | 1 |
| Nonuniform ±10° | 3° | 97.73316 | 339.06412 | 112.51483 | 97.73326 | 97.73326 | 1 |
| Nonuniform ±10° | 5° | 101.09066 | 364.81953 | 101.09070 | 101.09069 | 101.09064 | 5 |
| Nonuniform ±15° | 0° | 94.79362 | 94.79357 | 94.79362 | 94.79360 | 94.79362 | 2 |
| Nonuniform ±15° | 3° | 96.62687 | 96.62693 | 112.51483 | 96.62698 | 96.62698 | 1 |
| Nonuniform ±15° | 5° | 97.92888 | failed | 97.92891 | 97.92891 | 97.92883 | 5 |

There are 12 screened winners, no rejected candidates, no missing winners, and
zero extra refinement solves. Every winner passes all 19 path states and all
361 collision states / 43,320 pair tests, without collisions, unexpected contacts,
ambiguities or folding failures. Positive-area stacking at exact pi is allowed
as in earlier diagnostics. The formal run took about 80.4 seconds excluding
export; timing depends on hardware.

## Official nominal references without redesign

Use the existing tight-cap material-sweep winners as the official nominal
reference. Their parameters are unchanged and evaluated across both wider
windows on the 401-point grids:

| Saved nominal design | Activation half-width | Worst width (cm) | Worst length (cm) | Worst activation |
|---|---:|---:|---:|---:|
| Uniform | 3° | 44.829985 | 29.283403 | 93° |
| Uniform | 5° | 44.262910 | 28.789362 | 95° |
| Nonuniform ±5° | 3° | 44.969265 | 29.364205 | 93° |
| Nonuniform ±5° | 5° | 44.451486 | 28.925521 | 95° |

Both widths and lengths attain their minima at the listed upper endpoints.
All four reference assessments fail length >=30 cm. These measurements are
separate from the new guarded nominal winners and re-optimized window winners.
The source report is hashed and remains byte-for-byte unchanged.

## Scratch-pilot comparison

The user supplied these approximate pilot footprints (cm²), with three starts
for nonzero windows, five solve activation samples, 101 deployment verification
samples, and a passing 361-state collision screen for all ±15° finalists:

| Activation window | Uniform | Delta ±5° | Delta ±10° | Delta ±15° |
|---|---:|---:|---:|---:|
| Nominal | 109.95 | 104.84 | 95.20 | 94.79 |
| ±3° | 112.51 | 108.71 | 97.73 | 96.63 |
| ±5° | 115.39 | 114.06 | 101.09 | 97.93 |

The largest absolute formal-minus-pilot difference is 0.00804164232124549 cm²
(delta ±5°, activation ±5°), under 0.01%. The footprint differences are small.
The formal protocol adds the common guard, five starts, and denser 401-point
verification. Approximate pilot values and the lack of pilot parameter/search
traces prevent attributing each tiny change to a specific cause. Both runs'
±15° finalists pass sampled collision screening. Pilot figures never enter
the objective, constraints, initial points, ranking or acceptance.

## Reproduction and outputs

```sh
conda run -n origami python -m folding_demo.deployment_window_study
conda run -n origami python -m pytest -q
```

CLI options are `--material-sweep` and `--output-dir`. Outputs go separately to
`outputs/deployment_window_study/`:

- `report.json`: cap and guard at full precision, all settings/starts, runtime
  versions, source hash, all 60 solver results/callback histories/search traces,
  per-start feasibility, ranked candidate checks, full dense winner measurements,
  path/collision checks, original/guarded margins, activity and pilot comparisons.
- `summary.csv`: 12 cells with footprints, penalties/savings, material/slack,
  worst spans and activation values, delta, corner-limit excess, active limits,
  collision status, and winning origins. Missing winners have explicit status.
- `per_start_results.csv`: every planned/refinement run, initial feasibility,
  solver success/status/message, returned feasibility, best numerical footprint,
  distinct evaluation counts, geometry failures and search time.
- `nominal_reference_windows.csv`: four without-redesign reference assessments.
- `deployment_window_study.png`: screened footprint versus activation-window
  half-width, with distinct crease-design delta labels for all four settings.

All 94 tests pass, including eleven new tests for guarded configuration and paired
starts, separate activation inequalities, legacy evaluator compatibility, dense
worst-span measurement, candidate rejection/continuation, exactly one refinement
round, missing-winner behavior, 60-solve scheduling, comparison denominators,
strict original-threshold rejection of tolerance-level shortfalls, and retained
solver failure. Existing upstream checksum and folding tests still pass.

This is sampled verification of ideal zero-thickness states. It does not certify
continuous-window coverage, continuous collision freedom, layer ordering,
finite-thickness manufacturability or a physical distribution of activation
errors. The ±3° and ±5° errors are hypothetical; local multi-start SLSQP provides
no global-optimum guarantee.
