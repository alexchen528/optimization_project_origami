# Material-budget sweep: five fixed starts for each family and cap

This experiment asks how the extra boundary-angle variable changes the best
screened folded footprint as a shared sheet-area cap is loosened. It preserves
the original cap-16 benchmark as a read-only reference and does not rerun random
sampling or change the mesh, deployed requirements, or collision rules.

## Experimental settings

Load full-precision `(a*,b*,alpha*)` from the saved uniform `solver.returned_point`.
Rebuild that design using the current evaluator and independently measured panel
areas. The measured first cap is **10.48379401448461** area units. It is not a
rounded constant or a value copied from the old measurements. The cap sequence is
`[10.48379401448461,10.75,11.00,11.50,16.00]`.

Use these same five starts at every cap:

| ID | Uniform parameters |
|---|---|
| 1 | `(a*,b*,alpha*)` |
| 2 | `(1,1,pi/3)` |
| 3 | `(a*,b*,alpha* - pi/36)` |
| 4 | `(a*,b*,alpha* + pi/36)` |
| 5 | `(1.10*a*,0.90*b*,alpha*)` |

Pair each with nonuniform delta=0. Construct the starts once and reuse them
without continuation or feasibility repair. Use `optimize_design` directly;
the convenience nonuniform command resets the initial point and therefore is
not used to launch these starts. Five caps times two families times five starts
gives exactly **50 solves**. Initially infeasible starts are retained.

Keep the 4x4 mesh, Miura branch, fixed anchor-frame rule, exact gamma=pi objective,
gamma=pi/2 deployed width >=4 and length >=3, variable bounds, and all panel limits.
The new shared `enforce_panel_limits` configuration option permits explicit panel
constraints for uniform designs too. Both sweep families set it true and supply
the same 259 measured inequalities. Uniform remains a three-variable family;
nonuniform adds delta in [-5,+5] degrees. Existing uniform-demo defaults remain
available, where a/b/alpha bounds imply its uniform panel limits.

Use float64, radians, and normalized units (1 length unit = 10 cm; 1 area unit
= 100 cm²). SLSQP settings stay maxiter=200, ftol=1e-9, eps=1e-6; geometry tolerance
stays 1e-10 and normalized feasibility tolerance 1e-6. As in the existing runner,
each solve divides its objective by its own initial footprint. Paired families
have identical initial geometry and normalization, reused across caps.

## Numerical results versus independently screened winners

Each solve records initial geometry/feasibility, solver success and message,
returned-point feasibility, the entire search trace/feasible archive, and the
best numerically feasible candidate. A feasible archive can include a seed or
finite-difference probe; its existence is separate from convergence.

For each family/cap, pool **all search-feasible points from all five starts**.
Preserve exact duplicates and every start/evaluation origin. Rank by footprint
then pooled insertion order. Reuse the benchmark's ranked verifier: rebuild and
check constraints/bounds/features, validate the existing 19-state path, and apply
the same 361-state, 120-pair-per-state collision screen. Unexpected contacts,
inconclusive checks and failures reject a candidate. Stop at the first passing
candidate; record all preceding rejections. Missing winners are explicit nulls,
not replaced with another cap's result or an unscreened point.

The JSON distinguishes the ten pooled screened winners from all fifty per-start
numerical results. Full fresh evaluations, path checks, collision summaries,
winning start/evaluation IDs, and active constraints are retained. A constraint
is called numerically active when its absolute normalized margin is <=1e-6.
This is an acceptance-level classification, not a KKT multiplier analysis.

## Observed screened results

| Cap | Uniform footprint | Nonuniform footprint | Reduction | U start | N start |
|---|---:|---:|---:|---:|---:|
| 10.48379401448461 | 1.099470985 | 1.048365585 | 4.648181% | 3 | 3 |
| 10.75 | 1.099470332 | 1.041137245 | 5.305563% | 3 | 4 |
| 11.00 | 1.099470172 | 1.037393335 | 5.646068% | 3 | 1 |
| 11.50 | 1.099470172 | 1.035691857 | 5.800823% | 3 | 1 |
| 16.00 | 1.099470172 | 1.035691793 | 5.800828% | 3 | 2 |

The gain persists at the tightest common cap. It increases as more material is
available, then is essentially saturated by cap 11.50. This is a statement about
the prescribed starts and acceptance tolerances, not a global-optimum proof.

| Cap | Uniform material | Nonuniform material | Nonuniform cap slack | N cap active? |
|---|---:|---:|---:|---|
| 10.48379401448461 | 10.483727661 | 10.483795538 | -1.5230805e-6 | yes |
| 10.75 | 10.483818940 | 10.750003935 | -3.9353260e-6 | yes |
| 11.00 | 10.483823442 | 11.000002697 | -2.6971553e-6 | yes |
| 11.50 | 10.483823442 | 11.351147224 | +0.148852776 | no |
| 16.00 | 10.483823442 | 11.350970107 | +4.649029893 | no |

The nonuniform material cap is active at the first three samples and slack at
11.50 and 16. Selected loose-cap designs use about 11.351 area units; the grid
does not identify an exact critical cap. Uniform screened winners have slack at
all five caps, including a small positive 6.635e-5 slack at the first cap. Their
footprints vary by less than 1e-6 area units across caps.

All uniform winners have active deployed length, a's lower parameter bound, and
the lower feature limit on 32 panel-edge incidences. Every nonuniform winner has
active deployed length, delta's +5-degree upper bound, and the lower feature
limit on four interior edges (eight panel incidences). Material is additionally
active at the first three nonuniform caps. Winning width and corner-angle limits
are slack. Individual active panel IDs and normalized margins are in the JSON.

### Exact spans and numerical acceptance

The JSON/CSV preserve full precision; tables here round only for display. Negative
cap slack and deployment margins are not replaced with zero. Nonuniform winners:

| Cap | Deployed width | Deployed length | Normalized maximum violation |
|---|---:|---:|---:|
| 10.48379401448461 | 4.570392016 | 2.999997018721066 | 9.9375964e-7 |
| 10.75 | 4.755437915 | 2.9999983834711044 | 5.3884297e-7 |
| 11.00 | 4.919346486 | 2.999997379031081 | 8.7365631e-7 |
| 11.50 | 5.139118592 | 2.9999976653368545 | 7.7822105e-7 |
| 16.00 | 5.139010353 | 2.9999974845783157 | 8.3847389e-7 |

Uniform widths range from 4.5639677635 to 4.5640429496 and lengths from
2.9999971162 to 2.9999997789. Their maximum normalized violations range from
7.37e-8 to 9.61e-7. Every winner is accepted within the common 1e-6 tolerance,
rather than asserted to meet exact arithmetic inequalities. For the tightest
nonuniform winner, the area exceeds its cap by 1.523080499e-6 and length falls
short by 2.981278934e-6; normalized material/length margins are approximately
-1.45e-7 and -9.94e-7. All signed raw margins and shortfalls remain visible.

## Initialization dependence and failure accounting

All 50 solves reported success and returned numerically feasible points. Twelve
starts were initially feasible and 38 were initially infeasible. Geometry failures
were zero. Every family/cap pool had a winner; all ten first-ranked candidates
passed independent verification, with no rejected candidates or missing winners.
Every winning collision screen checked all 361 states and 43,320 pairs with no
unexpected/inconclusive events, allowing endpoint stacking only at exact pi.

Solver success did not imply equivalent quality. Best numerical footprints from
the original unit start (ID 2), before pooled screening, were:

| Cap | Uniform start 2 | Nonuniform start 2 |
|---|---:|---:|
| 10.48379401448461 | 3.431687190 | 2.974254546 |
| 10.75 | 3.324421610 | 1.041137439 |
| 11.00 | 3.217732855 | 1.037393629 |
| 11.50 | 2.986370120 | 1.097780539 |
| 16.00 | 1.099470983 | 1.035691793 |

Uniform unit-start outcomes at the four tight caps have width, length and material
constraints active at a different feasible parameter branch. Starts 1, 3, 4 and
5 reach footprints near 1.09947. Nonuniform start 2 also has worse numerical
outcomes at the tightest cap and cap 11.50. The latter is a near-uniform point
(delta about 3.11e-7 degrees, a about 0.5, b about 2, alpha about 37.832 degrees),
underscoring that these rows are local numerical outcomes rather than certified
uniform optima. Per-start numerical candidates are not all collision screened;
the pooled verifier stops once a better ranked candidate passes.

The 50-row per-start CSV exposes every initial-feasibility flag, solver status,
returned feasibility, archive availability, best numerical area/material/spans,
cap slack, violation, evaluation counts and timing. Failures would remain in
those rows even if another start supplied a screened winner.

## Cap-16 comparison with the existing benchmark

The benchmark remains the unchanged single-start reference:

- Its nonuniform selected footprint is 1.035691857299616. Sweep start 1 exactly
  reproduces its parameters, footprint, and 45 search evaluations.
- The five-start sweep selects nonuniform start 2 at 1.0356917926902665, smaller
  by only 6.460934965e-8 area units. Both are numerically feasible archive probes
  from the same solution region under the same 1e-6 acceptance tolerance.
- The sweep's uniform start-3 winner is 1.0994701716882547, versus the benchmark
  baseline 1.099471052217147: a decrease of 8.805288922e-7. Its normalized length
  violation is 9.6126e-7, versus essentially zero for the saved solver return.

Additional starts and finite-difference/acceptance-level differences therefore
explain the tiny changes. The resulting relative reduction is 5.800828% rather
than 5.800898%; this is not evidence of a new substantive cap-16 gain. The common
setup is a shared cap, not exactly equal actual sheet usage between families.

## Reproduction and artifacts

```sh
conda run -n origami python -m folding_demo.material_budget_sweep
conda run -n origami python -m pytest -q
```

CLI overrides are `--uniform-report`, `--benchmark-report`, and `--output-dir`.
No dependencies were added or upgraded. The observed sweep took about 70.5 s
excluding export. Outputs are under `outputs/material_budget_sweep/`:

- `report.json`: full cap precision and starts; settings; all 50 solver reports,
  callback histories and distinct evaluation traces; pooled candidate origins;
  independent checks/rejections/winners; exact material, spans, constraints and
  binding margins; cap-16 comparison; runtime versions and unchanged input hashes.
- `summary.csv`: five paired rows with both footprints, percentage reduction,
  material usage and signed slack, spans, violations, binding constraints, winning
  starts and collision status. Missing winners have explicit status/empty values.
- `per_start_summary.csv`: all 50 numerical run summaries, separate from the winners.
- `material_budget_sweep.png`: screened footprint versus true cap values, with a
  tight-cap zoom. Filled markers indicate active caps, open markers slack; the
  prior single-start cap-16 benchmark is overlaid for reference.

All input reports remain byte-for-byte unchanged. The 83-test suite includes
fixed paired starts and fifty-solve scheduling, identical measured panel limits,
full-precision first-cap derivation, retained failed/infeasible-start records,
pooled rejection/start origins, missing-winner handling, and unrounded small
violations. Conclusions are limited to the prescribed starts and sampled
zero-thickness geometry; they do not certify global optimality, continuous-path
collision freedom, layer ordering, or finite-thickness manufacturability.
