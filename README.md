# Miura folded-footprint optimization

CMU optimization course project: a reproducible 4-by-4 rigid-panel folding demo
and constrained SLSQP optimization of uniform Miura and one controlled nonuniform
boundary-angle perturbation. The demo and optimized uniform baseline remain
available. A standalone sampled self-collision diagnostic checks the two saved
optimized designs. A matched-budget benchmark compares nonuniform SLSQP with 20
seeded uniform random searches at the current material cap 16.
A separate paired multi-start sweep measures the uniform/nonuniform tradeoff
at five material caps, including the uniform baseline's full-precision sheet area.
A deployment-window study compares wider crease-design bounds while requiring
deployed spans across hypothetical activation errors at the tightest sheet cap.
A [panel-layout and deployed-width sweep](docs/Panel-Layout-Sweep.md) compares
four rectangular meshes and four width targets at that cap.
The [near-closure study](docs/Near-Closure-Study.md) replays two saved 4×6
designs and compares package height and crease closure near 180°.
The [enclosure redesign](docs/Enclosure-Redesign-Study.md) compares those
families under a 4 cm package-height allowance over 177°–180°.
The [4×4 transfer study](docs/Near-Closure-Transfer-Study.md) tests the
crease and height predictions on the saved 4×4 winners.
The [crease-control study](docs/Crease-Control-Study.md) applies the same
local angle allowance at different hinges on the saved designs.
The [final baseline audit](docs/Final-Baseline-Audit.md) reruns the three
4×4 footprint comparisons with paired starts and a dense near-closure screen.

## Environment and commands

Run from this repository's root using conda environment `origami`. Tested with
Python **3.12.16**, NumPy **2.5.4**, SciPy **1.18.1**, Matplotlib **3.11.2**, and
pytest **9.2.0**. SciPy was already installed and compatible with the existing
NumPy; no packages were upgraded. `requirements.txt` pins the tested snapshot,
including transitive dependencies. Verify an existing environment with:

```sh
conda run -n origami python --version
conda run -n origami python -m pip check
```

If dependencies are missing, use
`conda run -n origami python -m pip install -r requirements.txt`.
On another machine, create the environment with `conda env create -f environment.yml`.
These pins are a tested snapshot, not a platform-specific conda binary lock.
In VS Code, select the `origami` interpreter.

```sh
conda run -n origami python -m folding_demo
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m folding_demo.optimize
conda run -n origami python -m folding_demo.optimize_nonuniform
conda run -n origami python -m folding_demo.screen_collisions
conda run -n origami python -m folding_demo.benchmark
conda run -n origami python -m folding_demo.material_budget_sweep
conda run -n origami python -m folding_demo.deployment_window_study
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.layout_sweep --workers 8
conda run -n origami python -m pytest -q
```

Plotting uses the headless Agg backend and a repository-local `.cache/matplotlib`
directory. No GUI, full upstream installation, editable install, or runtime
network access is required. Numerical results are deterministic; PNG/NPZ bytes
can differ across platforms or library versions.

## Uniform formulation and configuration

The baseline uses 16 quadrilateral panels and 25 vertices, with the existing
Miura mountain-valley branch (`sigma=-1`). Optimize three continuous variables:

| Variable | Meaning | Initial | Bounds |
|---|---|---:|---:|
| `a` | Uniform left-boundary crease length | 1.0 | [0.5, 2.0] |
| `b` | Uniform bottom-boundary crease length | 1.0 | [0.5, 2.0] |
| `alpha` | Base angle supplied to `create_miura_angles` | 60 degrees | [30, 80] degrees |

Calculations use float64, radians, and normalized units. **1 length unit = 10 cm;
1 area unit = 100 cm².** Physical-unit conversion never enters the solver.
The engine activation parameter `gamma` is used directly: deployed is `pi/2`,
fully folded is **exactly `pi`**, and 0 is the flat reference. Gamma is not a
common dihedral angle for every crease.

Minimize folded enclosing projected rectangle area `A_f`, subject to:

- Deployed projected width `W_d >= 4.0`.
- Deployed projected length `L_d >= 3.0`.
- Total panel material area `M <= 16.0`.
- Variable bounds and finite, nondegenerate, rigid, planar geometry.

`folding_demo/config.py` contains the single `UniformMiuraConfig` object with all
requirements, bounds, initial parameters, units, prescribed states, and settings.
Angles can be entered there with `math.radians(degrees)`. SLSQP uses numerical
derivatives (`jac=None`), explicit bounds, and defaults `maxiter=200`, `ftol=1e-9`,
`eps=1e-6`. The objective is `A_f / A_f(initial)`. Inequality values are feasible
when nonnegative:

```text
W_d / 4.0 - 1
L_d / 3.0 - 1
1 - M / 16.0
```

Independent numerical feasibility accepts normalized constraint and bound
violations up to **1e-6**, separately from solver settings. Bound margins are
divided by the variable's bound interval. Geometry tolerance remains **1e-10**.
Override only solver settings/output location from the command line, for example:

```sh
conda run -n origami python -m folding_demo.optimize --maxiter 200 --ftol 1e-9 --eps 1e-6 --output-dir outputs/uniform_miura
```

For programmatic use, call `evaluate_design((a, b, alpha_radians), config)` from
`folding_demo.evaluate` or `optimize_uniform(config)` from `folding_demo.optimize`.
The evaluator returns measurements, physical and normalized margins, bound
margins, geometry residuals, validity/feasibility flags, and a failure reason.
It rebuilds each design and cross-checks geometric material area against
`panel_rows*panel_columns*a*b*sin(alpha)`.

## Reference frame and validation

Every `set_gamma` call uses `should_center=False`. For **each candidate**, construct
a frame once from its flat last panel (zero-based row 3, column 3 for the baseline).
The origin is corner 0. The x axis follows 0→1, and the y axis points
toward corner 3 with the x component removed; z is x cross y. Reuse this frame
for every state of that candidate. With basis columns `B`, row-vector coordinates
are `(vertices_world - origin) @ B`. The same construction rule applies across
designs; neither the frame nor the rectangle is optimized over rotations.

Width/length are x/y bounding extents, including empty space. Footprint is their
product, not projected panel union area. All vertices must be coplanar at the
exact folded endpoint before it is interpreted as a footprint. Material area
sums all panels, including stacked panels separately.

Independent NumPy checks compare all four edges and both diagonals of each panel
against that candidate's flat seed, and test dimensionless panel planarity.
The selected candidate is rebuilt outside the evaluation cache and rechecked
against exact requirements and bounds. Its folding path is then validated at
19 angles: 17 evenly spaced values on `[0, pi]`, plus `1e-6` and `pi-1e-6`.
The checks include finite coordinates, nondegeneracy, endpoint coplanarity,
anchor stationarity, a nonflat deployed state, and repeatability.

The adapter explicitly converts marching's 5-by-5 sigma array into folding's
6-by-6 convention. It also evaluates the engine's crease-angle relation with an
equivalent half-angle `atan2` expression. The original `arccos` calculation loses
precision near endpoints for some sector angles, producing planarity errors
around `1e-10` to `4e-10`. The adapted arithmetic reduces tested residuals to
around `1e-15`, without angle substitution, tolerance relaxation, or upstream
source changes. See `docs/Uniform-Miura-Baseline.md` for the derivation.

## Results and saved artifacts

The tested default run reported SLSQP success in 10 iterations with 41 unique
design evaluations and zero geometry failures. These counts are observations,
not required regression targets.

| Quantity | Initial | Selected feasible archive candidate |
|---|---:|---:|
| `a` | 1.000000 | 0.500000 |
| `b` | 1.000000 | 1.534352 |
| `alpha` (degrees) | 60.000000 | 58.659362 |
| Deployed width | 4.400000 | 4.564019 |
| Deployed length | 3.117691 | 2.999999774 |
| Material area | 13.856406 | 10.483797 |
| Folded width | 3.000000 | 2.574602 |
| Folded length | 0.866025 | 0.427045 |
| Folded rectangle area | 2.598076 | 1.099471 |

The folded area decreases by **57.68%**. The selected candidate passes a fresh
evaluation and all 19 path samples. Its active requirements are deployed length
and the lower bound on `a`; width and material constraints have slack.
Its deployed-length shortfall of about `2.26e-7` length units corresponds to a
normalized violation of `7.54e-8`, within the independent `1e-6` tolerance.

The archive includes all valid evaluations feasible within that tolerance,
including the seed and finite-difference probes. The selected point here is a
probe with slightly smaller area than SLSQP's returned point. The latter has
deployed length `3.000000000001` and folded area `1.099471052`. Both points and
their unmodified residuals are saved separately. An archived seed or feasible
fallback never changes the solver's success flag. Failed solves still write
reports; the command exits nonzero if the solver fails, its return is infeasible,
the selected candidate fails acceptance, or geometry failures prevent progress.

Optimization writes to `outputs/uniform_miura/` by default:

- `report.json`: configuration, versions, seed, solver return/termination,
  selected candidate, margins, geometry/path residuals, archive, failure reasons,
  evaluation counts, elapsed solve/validation time, and collision status.
- `history.csv`: initial point and **actual callback iterates**, preserving
  duplicates, objective increases, and infeasible iterates. Line searches and
  finite-difference probes are not inserted as iterations.
- `convergence.png`: actual footprint and maximum normalized violation over
  callback indices. No best-so-far curve replaces the history.
- `comparison.png`: initial/selected deployed 3D views and folded plan views
  with enclosing rectangles, consistent scales, and fixed anchor axes.
- `initial_coordinates.npz`, `selected_coordinates.npz`: flat, deployed, and
  folded `(25,3)` coordinates in each design's frame; cyclic `faces` `(16,4)`;
  parameters, exact activation angles, and world frame origin/basis.

The original demo still writes `outputs/miura_states.png`, `miura_states.npz`,
and `miura_report.json`. Both commands accept `--output-dir PATH`.

## Nonuniform boundary-angle milestone

The research question is whether one controlled change to boundary sector angles
can improve on optimized uniform Miura while meeting the same deployed-size and
material requirements. Keep `a`, `b`, and `alpha` with their existing bounds, and
add `delta` in **[-5, +5] degrees** (radians internally). Each candidate starts with
fresh boundary arrays from `create_miura_angles`, then applies exactly:

```python
angles_bottom[:, 1] += delta
```

Both entries of the second column receive the same adjustment. Marching determines
the interior geometry; interior lengths are not assumed to equal `a` and `b`.
`delta=0` reproduces the uniform geometry and measurements. All interior marching
sigmas must retain the prescribed Miura branch. Every design uses its own flat
last-panel frame under the same construction rule.

`NonuniformMiuraConfig` in `folding_demo/config.py` inherits the requirements,
units, solver settings, and tolerances. It adds limits on **every resulting flat
panel edge** and **every resulting flat panel corner**:

- Edge length in `[0.5, 2.0]`.
- Acute-equivalent corner angle `q = min(theta, pi-theta)` in `[30, 80]` degrees.

For each measured feature `v`, supply `v/minimum - 1 >= 0` and
`1 - v/maximum >= 0` to SLSQP. This gives 259 inequalities: 3 original requirements,
128 edge margins, and 128 corner margins. Shared edges appear for both incident
panels. Convexity/nondegeneracy is checked before interpreting interior angles.
Physical margins and every individual normalized margin are saved, along with
all edge lengths and corner angles. Feature violations are included in feasibility,
the archive acceptance rule, history, and convergence plot.

Material usage is the actual sum of panel areas from 3D triangle measurements,
independently cross-checked with shoelace areas of the flat panel polygons.
`16*a*b*sin(alpha)` remains a check only at `delta=0`; the nonuniform report sets
that analytic proxy to null. No proxy is used as the nonuniform material constraint.

Run the uniform optimization first if its saved report is absent, then:

```sh
conda run -n origami python -m folding_demo.optimize_nonuniform
```

The command reads the full-precision **solver returned point** from
`outputs/uniform_miura/report.json`, re-evaluates it and its 19-state folding path,
and starts the four-variable solve there with `delta=0`. It never uses rounded
displayed parameters, old saved measurements, or the uniform archive selection
as the baseline. A missing/failed/infeasible baseline is diagnosed explicitly.
The numerical runner, exact-key cache, feasible archive, final independent
rebuild, and failure handling are shared with the uniform solver.

The observed run on November 8, 2026 converged in 9 iterations and 45 unique design
evaluations with no geometry failures. These measurements are observations, not
optimization targets or assertions of a particular optimum:

| Quantity | Re-evaluated uniform solver return | Selected nonuniform candidate |
|---|---:|---:|
| `a` | 0.500000000 | 0.514475634 |
| `b` | 1.534351790 | 1.426593395 |
| `alpha` (degrees) | 58.659327543 | 69.401852971 |
| `delta` (degrees) | 0 | 5 |
| Deployed width | 4.564015862 | 5.139118592 |
| Deployed length | 3.000000000 | 2.999997665 |
| Material area | 10.483794014 | 11.351147224 |
| Folded rectangle area | 1.099471052 | 1.035691857 |
| Flat edge range | [0.500000, 1.534352] | [0.500000047, 1.612809524] |
| Acute corner range (degrees) | [58.659328, 58.659328] | [69.401853, 74.401853] |

The measured footprint is **0.063779195 area units smaller (5.80%)**, using
**0.867353210 more material area units (8.27%)**, within the same material cap 16.
The deployed-length constraint, `delta` upper bound, and four unique interior
edges at their lower feature limit are active (eight panel-edge incidences at
vertex-grid column 2). No corner-angle feature limit is active. The `a` lower
parameter bound is no longer active.

The selected archive point is a derivative probe with normalized deployed-length
violation `7.78e-7`, below the independent `1e-6` acceptance tolerance. Its raw
length shortfall of `2.33e-6` is reported unchanged. SLSQP's returned point is
saved separately: folded area `1.035692560`, deployed length `2.999999999785`,
maximum normalized violation `7.16e-11`. Solver success, numerical feasibility,
geometry validity, and improvement remain separate assessments.

The selected candidate passes a fresh evaluation of all requirements, bounds,
edges, and corners, plus the existing 19-angle folding-path validation with exact
endpoints. Its maximum rigidity/planarity residual is below `6.5e-15` against
tolerance `1e-10`. At four representative interior folding angles, its stable
adapter coordinates agree with the unmodified upstream engine within scaled
error `7.3e-15`; this comparison is also recorded in its path-validation report.

New outputs go to **`outputs/nonuniform_miura/`**, leaving the saved uniform
baseline available: `report.json`, true callback `history.csv`, `convergence.png`,
and `comparison.png` with uniform/nonuniform flat crease patterns and folded
footprints side by side, including material usage. `initial_coordinates.npz`
contains the re-evaluated uniform baseline, and `selected_coordinates.npz`
contains the selected nonuniform design; both include flat/deployed/folded
coordinates, cyclic faces, frame metadata, and `parameters_a_b_alpha_delta`.
The JSON includes the baseline's source, current measurements/path validation,
all feature margins, active constraints, comparison deltas, runtime versions,
and counts. CLI options include `--uniform-report`, `--output-dir`, `--maxiter`,
`--ftol`, and `--eps`.

For programmatic evaluation use `evaluate_design((a,b,alpha,delta),
NonuniformMiuraConfig())`; `optimize_nonuniform(config, uniform_report)` always
replaces the initial guess with the saved uniform solver return plus zero delta.
See `docs/Nonuniform-Miura-Milestone.md` for the milestone record. Optimization tests
includes zero-delta equivalence, nonzero folding/upstream agreement, interior
feature violations, polygon-area checks, independent final acceptance, exact
delta cache keys, exports, and honest failure handling.

## Standalone sampled self-collision diagnostic

```sh
conda run -n origami python -m folding_demo.screen_collisions
```

This post-optimization command reads the uniform `solver.returned_point` and
nonuniform `selected_feasible_candidate` from their saved reports at full
precision. The latter is the candidate behind the reported 5.80% improvement.
It rebuilds both with `MiuraDemo` and checks the same 361 evenly spaced activation
values on `[0,pi]`, including exact `pi/2` and `pi`. All 120 unordered panel pairs
are checked per state, including neighbors. Input JSON files are read-only;
their SHA-256 hashes and unchanged-byte checks are recorded in the separate
`outputs/collision_screen/report.json`.

The NumPy predicate uses bounding boxes, plane-intersection segments, and convex
polygon clipping. It permits contacts confined to shared mesh vertex IDs and
shared creases, flags noncoplanar interior crossings and positive-area coplanar
overlaps before pi, and records unexpected point/edge contacts separately.
Positive-area coplanar stacking is allowed only at exactly pi. Tolerances scale
with each flat mesh diameter; tolerance-sensitive cases are inconclusive and
flagged pairs receive nearby activation rechecks. See
`docs/Sampled-Collision-Screen.md` for the algorithm, thresholds, and report fields.

The actual saved-design run found:

| Primary-sample result | Uniform solver return | Selected nonuniform |
|---|---:|---:|
| States checked conclusively | 361 / 361 | 361 / 361 |
| Panel-pair checks | 43,320 | 43,320 |
| Disjoint pair-states | 28,080 | 28,080 |
| Allowed shared-edge contacts | 8,640 | 8,640 |
| Allowed shared-vertex contacts | 6,480 | 6,480 |
| Allowed stacking pairs at exact pi | 120 | 120 |
| Interior crossings / earlier coplanar overlaps | 0 / 0 | 0 / 0 |
| Unexpected edge / point contacts | 0 / 0 | 0 / 0 |
| Inconclusive checks / failed folding states | 0 / 0 | 0 / 0 |

**The 5.80% footprint gain survives this sampled zero-thickness screen.** No
flagged states occurred, so no first-flag images were needed. For a flagged run,
the JSON records gamma, panel IDs, original shared features, geometric witnesses,
tolerance classifications, and nearby rechecks; the command saves a first-flag
panel-highlight plot for each affected design. Failures and ambiguity remain
visible in the overall result. CLI overrides are `--uniform-report`,
`--nonuniform-report`, and `--output-dir`.

Collision tests include contact fixtures, shared-edge/shared-vertex
cases, neighboring overlap before and at the exact endpoint, tolerance ambiguity,
nearby rechecks, failure visibility, read-only input handling, and plot export.

## Matched-budget benchmark at material cap 16

```sh
conda run -n origami python -m folding_demo.benchmark
```

This standalone command runs the default nonuniform SLSQP solve once and uses
its actual **distinct search-design evaluation count**, N, as the per-trial
random-search budget. The observed N is **45**. Cache insertion order records
the common start, finite-difference probes, infeasible designs, and geometry
failures; repeated exact parameter keys do not consume another attempt. Setup,
the optimizer's normal final validation, and benchmark final verification have
separate counts/timings and do not increase N.

Each of 20 independent `numpy.random.default_rng(seed)` trials, seeds 0 through
19, first evaluates the full-precision optimized uniform solver return with
delta=0, then draws 44 distinct independent uniform points in the same four-variable
box. Invalid/infeasible draws consume budget. Requirements, all 259 inequalities,
bounds, tolerances, and material cap 16 are identical to SLSQP. Duplicate draws
would be recorded and resampled to reach N distinct designs.

For each method/trial, rank its numerically feasible searched candidates by
folded area. Independently rebuild and evaluate each candidate in that order,
validate the 19-state path, and run the existing 361-state, 120-pair-per-state
collision screen. Select the first candidate with feasible geometry/constraints
and no collision, unexpected-contact, or inconclusive screen flags. The baseline
receives the same independent verification. Verification is performed afresh
for every run, including repeated selections of the common start. No previous
optimization or collision result is used as a verification shortcut.

| Screened result | Folded area | Material area |
|---|---:|---:|
| Optimized uniform baseline | 1.099471052 | 10.483794014 |
| SLSQP | 1.035691857 | 11.351147224 |
| Random-search median (20 trials) | 1.099471052 | 10.483794014 |
| Best random-search trial | 1.099471052 | 10.483794014 |

SLSQP reported success (9 iterations), with 13 numerically feasible designs
among 45 attempts. Random trials had 3–9 feasible designs each, including the
shared start; together they used 900 attempts, including 11 geometry failures,
786 valid but infeasible designs, and 103 feasible designs. All 20 trials found
a passing candidate, but **0/20 improved on the uniform baseline** and **0/20 came
within 0.1% of SLSQP or beat it** (area <= 1.001 times SLSQP's screened area).
Every random trial's selected candidate was the shared start. SLSQP's selected
point appeared at distinct evaluation 39 and passed the same final checks.

The SLSQP search took about 0.088 s; its common final verification took 5.68 s.
Random median search/verification times were about 0.083/5.56 s. Baseline setup
and screening took 5.77 s, and SLSQP's usual additional final geometry/path check
took 0.026 s. These measured wall times are hardware-dependent observations.

`outputs/benchmark/report.json` records full settings, seeds, source hashes,
solver status, evaluation-order traces/counts, independent candidate rechecks,
selected parameters/measurements, screen counts/status, and separate times.
`search_trace.csv` and `search_trace.png` show the best **numerically feasible**
area after each actual distinct design evaluation; they are search traces, with
screened final selections reported separately in the JSON and
`screened_results.csv`. The plot includes SLSQP, random median, 25–75% and min–max
spread, and uniform baseline. Here all random best-so-far curves and their spread
coincide with the baseline. Callback iterations are not the plot's x-axis.

The source optimization/collision reports remain read-only, with hashes checked
after the experiment. CLI options are `--uniform-report` and `--output-dir`.
The 79-test suite includes distinct-budget accounting for duplicates, invalid
and infeasible attempts, seeded repeatability, probe/verification separation,
ranked acceptance/failure handling, and the relative comparison threshold.
See `docs/Matched-Budget-Benchmark.md` for the full experimental record.

For this start, box, and 45-attempt budget, SLSQP found a screened 5.80% reduction
that none of these 20 box-sampling trials found. This does not establish a global
optimum or general superiority across starts/budgets. The material cap is common;
actual material use differs. Tighter-cap experiments are a separate next step.

## Material-budget sweep with five paired starts

```sh
conda run -n origami python -m folding_demo.material_budget_sweep
```

This separate experiment runs 50 SLSQP solves: five fixed starts for each family
at each of five caps. The first cap is freshly measured from the saved optimized
uniform solver return: **10.48379401448461**, recorded without rounding. Remaining
caps are 10.75, 11.00, 11.50, and 16.00. Requirements, bounds, panel limits, states,
units, solver settings and feasibility tolerances remain fixed.

The starts are the saved uniform return; the original unit demo; the saved return
with alpha minus/plus 5 degrees; and `(1.10*a,0.90*b,alpha)`. Nonuniform starts add
delta=0. Starts are reused unchanged across caps, including initially infeasible
ones. The sweep calls the shared optimizer directly. Both families explicitly
enforce all 259 panel/coverage/material inequalities (`enforce_panel_limits=True`);
uniform parameter bounds already imply its panel limits, but explicit checks
make this comparison identical. Uniform has three variables, nonuniform four.

All search-feasible candidates from the five starts are pooled per family/cap.
They receive the same ranked fresh evaluation, path validation and 361-state
collision acceptance as the benchmark, until a winner passes. Per-start numerical
results and solver status remain separate from the screened pooled winner.

| Material cap | Uniform footprint | Nonuniform footprint | Reduction | Nonuniform sheet area |
|---|---:|---:|---:|---:|
| 10.48379401448461 | 1.099470985 | 1.048365585 | 4.64818% | 10.483795538 |
| 10.75 | 1.099470332 | 1.041137245 | 5.30556% | 10.750003935 |
| 11.00 | 1.099470172 | 1.037393335 | 5.64607% | 11.000002697 |
| 11.50 | 1.099470172 | 1.035691857 | 5.80082% | 11.351147224 |
| 16.00 | 1.099470172 | 1.035691793 | 5.80083% | 11.350970107 |

The nonuniform gain persists at the tightest common cap and grows as material
becomes available. Its material constraint is active at the first three caps and
has slack by 11.50; the loose-cap winners use about 11.351 area units. Every
nonuniform winner also has active deployed length, delta=+5 degrees, and lower
edge limits on four interior edges. Uniform winners have active deployed length,
a=0.5, and lower edge limits; their footprint is essentially flat across caps.
No winning corner-angle constraint is active.

All 50 solves reported success and returned numerically feasible designs; 38
starts were initially infeasible. All ten pooled winners passed the first ranked
candidate's full screen, with no rejected or missing winners. Initialization
still mattered: the unit start gave uniform numerical footprints 3.431687,
3.324422, 3.217733 and 2.986370 at the four tighter caps, while the other starts
found approximately 1.09947. Nonuniform unit-start outcomes were also worse at
the tightest cap (2.974255) and cap 11.50 (1.097781). These per-start results are
numerical only; the pooled screened winners are the comparison in the table.

Raw feasibility margins are preserved. The three tight nonuniform winners exceed
their caps by about 1.52e-6, 3.94e-6 and 2.70e-6 area units; their deployed-length
shortfalls are about 2.98e-6, 1.62e-6 and 2.62e-6 length units. All are within the
common normalized 1e-6 acceptance tolerance. The report also exposes every uniform
and loose-cap deployment residual rather than rounding displayed spans to 3.

At cap 16, nonuniform start 1 exactly reproduces the benchmark parameters and
1.035691857299616 footprint with 45 search evaluations. Pooling five starts selects
start 2 at 1.0356917926902665, only 6.46e-8 smaller. The pooled uniform winner is
8.81e-7 below the benchmark's saved uniform return. These tolerance-scale changes
explain the slightly different percentage (5.80083% versus 5.80090%); they are not
a new substantive improvement. The existing benchmark files remain available
unchanged as the reference.

Outputs under `outputs/material_budget_sweep/` are `report.json`, `summary.csv`
(five paired-cap rows), `per_start_summary.csv` (50 numerical runs), and
`material_budget_sweep.png` (full range and tight-cap zoom). They include actual
material used, signed cap slack, deployed spans, full-precision violations,
active constraints, winning start/evaluation origins, all statuses, rejected
candidates, and comparison with the benchmark. The JSON retains each solver's
history and search trace. See `docs/Material-Budget-Sweep.md` for settings,
initialization details, and limits. CLI options are `--uniform-report`,
`--benchmark-report`, and `--output-dir`. All 83 tests pass.

These are best screened results among the prescribed starts, not global optima.
The collision conclusion remains limited to the sampled zero-thickness states.

## Deployment-window study

```sh
conda run -n origami python -m folding_demo.deployment_window_study
```

The original cap is **10.48379401448461 area units = 1048.379401448461 cm²**,
loaded with the five paired starts from the material sweep. Four settings
(uniform, design-delta bounds ±5°, ±10°, ±15°) times three activation-gamma
windows (90° ±0°, ±3°, ±5°) times five starts give 60 planned SLSQP solves.
Gamma is the folding activation parameter; delta adjusts the boundary crease
design. The ±3° and ±5° activation errors are hypothetical.

Each solve tightens material by a relative 5e-6 and raises both span targets by
the same relative amount. Nonzero windows impose separate width/length
constraints at five activation values. Ranked candidates are independently
rebuilt and checked against the **original** material cap and 40 cm / 30 cm
span thresholds on 401 window samples (one for nominal), followed by the common
19-state path validation and 361-state collision screen. The existing normalized
1e-6 bounds/panel tolerance and 1e-10 geometry tolerance remain unchanged.

| Design setting | Nominal footprint (cm²) | Activation ±3° (cm²) | Activation ±5° (cm²) |
|---|---:|---:|---:|
| Uniform, delta=0 | 109.94756 | 112.51480 | 115.39654 |
| Design delta bounded ±5° | 104.83748 | 108.70829 | 114.06804 |
| Design delta bounded ±10° | 95.20014 | 97.73316 | 101.09064 |
| Design delta bounded ±15° | 94.79357 | 96.62687 | 97.92883 |

All 12 first-ranked candidates passed independent verification; no refinement
round was needed. Of 60 solvers, 59 succeeded. The unit start failed for design
delta ±15° with activation window ±5° (status 8, no feasible archive); it remains
in the results. Two failed geometry attempts in another solve are also retained.
All selected candidates have strictly positive original cap and deployment
margins. Every screen checked 361 states / 43,320 pairs without flags.

Widening the design-delta bounds helps at each tested activation window. At ±5°
activation, footprint savings over re-optimized uniform are **1.151%, 12.397%,
and 15.137%** for the three nonuniform settings. Their own-nominal footprint
penalties are 8.805%, 6.187%, and 3.307%, versus 4.956% for uniform. The ±15°
setting chooses delta about +11.23° to +11.42°, where the 80° corner-angle
constraint binds before the delta bound. The recorded maximum is about
**80.000057°**, a small excess accepted by the unchanged normalized tolerance.
Material use for that setting rises from 991.644 to 1046.253 cm² across the
windows; its cap remains slack.

Without redesign, the old saved uniform nominal winner has worst lengths
29.2834 / 28.7894 cm over ±3° / ±5° activation windows. The old nonuniform ±5°
winner reaches 29.3642 / 28.9255 cm. Both fall below the 30 cm requirement.
These separate reference assessments show the effect of incorporating the
activation window into optimization.

The formal footprints differ from the supplied scratch pilot by at most
0.00805 cm². This is consistent with the pilot's approximate reporting and the
formal run's guard, five starts rather than three for wider windows, and 401
verification samples rather than 101; pilot traces were unavailable to isolate
each effect. Saved tight-cap winners remain the official nominal reference.

`outputs/deployment_window_study/` contains `report.json`, the 12-row
`summary.csv`, 60-row `per_start_results.csv`, `nominal_reference_windows.csv`,
and `deployment_window_study.png`. Full-precision original/guarded margins,
worst-span angles, material usage, selected delta, corner angles, active limits,
solver failures and independent checks are preserved. Earlier reports remain
unchanged. See [Deployment-Window-Study.md](docs/Deployment-Window-Study.md) for
per-start outcomes and protocol. All 94 tests pass.

## Scope, engine, and attribution

The optimization reports retain their historical **collision status: not screened**;
the standalone screen is a separate diagnostic report. Numerical rigidity,
planarity, and a finite sampled screen do not certify continuous-path collision
freedom, layer ordering, or finite-thickness manufacturability. Exact endpoint panel
stacking is allowed in this ideal zero-thickness model. Enclosing deployed
dimensions do not establish a completely filled coverage rectangle. SLSQP is
a local method; this single-start baseline makes no global-optimum claim.

The adapter reuses Alon Sardas's
[RFFQMOrigami](https://github.com/AlonSardas/RFFQMOrigami), pinned at
`9a9566f0fb0f636c02ac07138a07fa027c78a133`. The vendored numerical core remains
byte-for-byte unchanged; tests verify `third_party/RFFQMOrigami/SHA256SUMS.json`.
See its `UPSTREAM.md` and preserved GPLv3 `LICENSE` for provenance. New project
code is GPL-3.0-only under the root `LICENSE`.

The core cites Feng, Dang, James, and Plucinsky, *The designs and deformations of
rigidly and flat-foldable quadrilateral mesh origami*,
https://doi.org/10.1016/j.jmps.2020.104018. Project scope and the numerical
integration note are in `docs/`; contributor conventions are in `AGENTS.md`.
