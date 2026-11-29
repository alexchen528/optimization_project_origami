# Matched-budget SLSQP versus uniform random sampling

A separate five-cap/five-start uniform-versus-nonuniform experiment is now
recorded in `Material-Budget-Sweep.md`. This benchmark and its saved cap-16
results remain the single-start, matched-evaluation-budget reference.

Research question: for the current optimized uniform start and four-variable
nonuniform box, does SLSQP find a smaller screened footprint than equally budgeted
uniform random sampling? This experiment uses only the existing material cap 16.

## Common model, initial point, and settings

Reuse the current 4x4 model, fixed Miura branch, anchor-frame construction,
float64/radians, exact gamma=pi objective, and gamma=pi/2 deployed state. Units
remain normalized (1 length unit = 10 cm, 1 area unit = 100 cm²).

Use `NonuniformMiuraConfig`: a,b in [0.5,2], alpha in [30,80] degrees, delta in
[-5,+5] degrees; width >=4, length >=3, material area <=16; every resulting panel
edge in [0.5,2] and every acute-equivalent corner in [30,80] degrees. All 259
inequalities, numerical feasibility tolerance 1e-6, and geometry tolerance 1e-10
are shared. SLSQP settings remain maxiter=200, ftol=1e-9, eps=1e-6.

The current nonuniform loader reads the full-precision optimized uniform
`solver.returned_point` from `outputs/uniform_miura/report.json`, adds delta=0,
and re-evaluates it before solving. Both methods start at this identical point:
a=0.5, b=1.5343517904809956, alpha=1.0237984026290745 radians, delta=0. The benchmark
also independently verifies this baseline with the same final acceptance used
for both methods. Saved optimization and collision outcomes are not reused as
acceptance evidence; their input hashes are retained and checked unchanged.

## Search budget and traces

Run the default nonuniform SLSQP solve once. Define N by the search evaluator's
exact-key cache at termination: each distinct parameter tuple counts once,
including the starting design, finite-difference probes, all infeasible points,
and expected failed geometry attempts. Cache hits consume no additional geometry
attempt. This run used N=45. N is measured, not hardcoded or derived from callback
iterations or SciPy's function-call counter.

The shared `EvaluationCache` now keeps a compact insertion-order trace as well as
the existing callback history and feasible archive. Each trace row records its
one-based evaluation index, full parameters, validity, feasibility, failure cause,
area/material/violation, and best numerically feasible area so far. This makes
finite-difference probes and failed attempts visible without rounding cache keys.

Random trials use independent `numpy.random.default_rng(seed)` generators for
seeds 0–19. Each starts with one evaluation of the common seed, followed by
independent uniform draws across the same box until N distinct attempts have
been evaluated. Thus this run gave each trial 44 new draws plus the start. An
invalid or infeasible draw consumes one attempt. An exact duplicate is recorded
as a cache hit and resampled. No duplicate draws occurred in the actual run.

Setup evaluations, the optimizer's usual final geometry/path checks, and final
benchmark acceptance checks are outside the search budget and timed and counted
separately. If a solver ever returns a point it did not search, evaluating that
return is counted as verification, not inserted into the search archive as a
free candidate. A focused test covers this distinction.

## Common independent final acceptance

For each run, rank all searched numerically feasible candidates by folded area,
breaking exact ties by evaluation order. For each in that order:

1. Rebuild with `evaluate_design` outside the search cache, checking exact bounds,
   requirements, flat panel features, rigidity/planarity, endpoint coplanarity,
   and geometric/polygon material-area agreement.
2. Rebuild a model for the existing 19-state path validation, including exact
   endpoints and interior upstream-engine agreement for nonzero delta.
3. Apply `screen_model` using the same 361 activation samples and 120 unordered
   panel pairs per state, with the documented shared-feature/endpoint/tolerance
   rules in `Sampled-Collision-Screen.md`.

Accept the first candidate with valid, numerically feasible geometry and a full,
conclusive screen with no collision, unexpected-contact, or inconclusive flags.
Otherwise continue to the next ranked candidate; if none passes, report a null
selection and `no_passing_candidate`. SLSQP success remains an independent field.
The verification function and ranking routine are identical for both methods.
Every run is verified independently, including all repeated selections of the
starting design. No cross-trial verification cache is used.

The report retains fresh evaluations, path residuals, collision counts/status,
all unexpected/inconclusive events and rechecks, and per-stage times. Repetitive
361-state geometry rows are omitted from the compact collision summaries; the
full sweep still runs. Search traces use only numerical feasibility and never
retroactively remove a point because of final screening.

## Actual result at cap 16

| Screened selection/statistic | Folded area | Material area |
|---|---:|---:|
| Optimized uniform baseline | 1.099471052 | 10.483794014 |
| SLSQP selected candidate | 1.035691857 | 11.351147224 |
| Median random-search result, 20 trials | 1.099471052 | 10.483794014 |
| Best random-search result | 1.099471052 | 10.483794014 |

SLSQP returned success, status 0, in 9 iterations. Its 45 distinct search attempts
contained 13 numerically feasible designs, 32 valid but infeasible designs, and
zero geometry failures. Its best passing candidate was search evaluation 39:
a=0.5144756343508219, b=1.4265933951569711, alpha=1.2112908413302856 radians
(69.40185297107602 degrees), delta=pi/36 (+5 degrees).

Each random trial used exactly 45 attempts. Per-trial feasible counts ranged
from 3 to 9, including the start. Across all 20 trials, 900 budgeted attempts
contained 103 feasible designs, 786 valid but infeasible designs, and 11 geometry
failures. Removing the 20 repeated starts leaves 83 feasible new box draws out
of 880 draws. None improved on the start, so every trial selected that start.

- Passing random trials: 20/20; trials without a passing candidate: 0.
- Random trials improving on the optimized uniform footprint: 0/20.
- Random trials within 0.1% of screened SLSQP or better: 0/20, where the criterion
  is random area <= 1.001 times the screened SLSQP area.

The baseline and each method/trial passed the first ranked candidate's full
verification. Every accepted screen checked all 361 states and 43,320 pairs with
zero unexpected or inconclusive events; endpoint stacking was allowed only at
exact pi. The SLSQP candidate's maximum normalized constraint violation is
7.7822e-7, within the common 1e-6 tolerance. Its raw deployed length shortfall
remains visible rather than clipped to zero. Its solver return and success flag
remain saved separately from the selected archive probe.

Observed wall times: SLSQP search 0.088 s; common selected-candidate verification
5.68 s; SLSQP's normal extra final geometry/path validation 0.026 s. Random median
search time was 0.083 s and median final verification about 5.56 s. Uniform setup
and baseline screening took 5.77 s. Total experiment time excluding export was
125.04 s. These are machine-dependent observations, separate from the matched
design-evaluation budget. No screening cost is charged as a search attempt.

For this start, bounds, and 45-attempt budget, SLSQP found a screened 5.80% reduction
that none of the 20 independent box-sampling trials found. This is an empirical
comparison at one budget/start, not a global-optimum certificate or universal
ranking of methods. All methods use a common material cap, not equal actual
material consumption; SLSQP uses about 8.27% more material than the baseline.
The collision conclusion applies only to sampled ideal zero-thickness states.
Tighter-cap experiments remain separate.

## Reproduction and outputs

```sh
conda run -n origami python -m folding_demo.benchmark
conda run -n origami python -m pytest -q
```

No dependency changes were required. CLI options are `--uniform-report` and
`--output-dir`. The default output directory is `outputs/benchmark/`:

- `report.json`: settings, runtime versions, read-only input hashes, budgets,
  seeds, setup/search/verification times and counts, solver result, evaluation
  traces, ranked independent checks, final selections, and summary statistics.
- `search_trace.csv`: all 945 per-run search attempts in actual distinct
  evaluation order, with raw areas/feasibility and best numerical area so far.
  Full parameter tuples for all attempts are retained in the JSON.
- `search_trace.png`: SLSQP trace, random median, 25–75% and min–max spread, and
  optimized uniform baseline. Random best-so-far curves all coincide with that
  baseline, so their bands collapse; the plot explicitly labels that fact.
- `screened_results.csv`: one row for SLSQP and each of the 20 random trials,
  with budget/feasibility counts, success/selection status, final area/material,
  collision status, and separate search/verification times.

The checkout keeps the [full report](../outputs/benchmark/report.json) and
[trace plot](../outputs/benchmark/search_trace.png). The command regenerates
the two CSV exports from the run records.

The plot is labeled as a **search trace**, not a collision-screened convergence
curve; screened final selections are separate. All previous optimization and
collision reports remain byte-for-byte unchanged. The 79-test suite includes
distinct budget accounting (duplicates, failures and infeasible points), seeded
repeatability, first-draw box sampling, probe/verification separation, ordered
acceptance/fallback/no-selection cases, failed validation counts, input export
protection, and the 0.1% relative comparison rule.
