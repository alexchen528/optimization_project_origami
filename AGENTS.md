# Origami optimization course project

Read `docs/` before changing the formulation. The current milestone adds one
controlled nonuniform boundary-angle adjustment to the optimized uniform-Miura
baseline on a fixed 4x4 quadrilateral-panel mesh. Sampled self-collision screening
is a standalone post-optimization diagnostic. A matched-budget SLSQP/random-search
benchmark is implemented at material cap 16. A separate five-cap, five-start
material-budget sweep compares both families. The deployment-window study adds
four crease-design settings and three hypothetical activation windows at the
tightest saved cap. Keep these experiments separate and earlier inputs read-only.
Keep code small and readable for an MS student.

Optimize uniform left-boundary length `a`, bottom-boundary length `b`, and base
sector angle `alpha` passed to `create_miura_angles`, retaining the Miura branch.
Initial `(a,b,alpha)=(1,1,pi/3)`; length bounds `[0.5,2]`, angle bounds `[30,80]`
degrees. Keep requirements, bounds, initial guess, units, and solver settings in
`folding_demo/config.py` (`UniformMiuraConfig` and `NonuniformMiuraConfig`).
Nonuniform adds `delta` in [-5,+5] degrees: create fresh boundary arrays with
`create_miura_angles`, then apply exactly `angles_bottom[:,1] += delta` to both
entries of the second column before marching. Delta=0 must reproduce uniform
geometry and measurements. Reuse the fixed Miura branch. The nonuniform runner
loads the full-precision uniform **solver returned point**, re-evaluates it with
current code, and starts there with delta=0. Do not use the archived selection
or rounded parameters as the baseline. All calculations use float64 and
radians in normalized units: 1 length unit = 10 cm; 1 area unit = 100 cm².

Minimize the fully folded enclosing projected rectangle area at exactly
`gamma=pi`, with deployed width >= 4 and length >= 3 at `gamma=pi/2`, and material
area <= 16. Upstream `gamma` is an activation parameter, not every crease's
dihedral angle. Never replace pi with a partial fold. Material area sums panels;
cross-check it against `16*a*b*sin(alpha)` only for uniform designs (delta=0).
Independently check material area using shoelace areas of the flat panel polygons.
For nonuniform designs, constrain every resulting flat panel edge to [0.5,2]
and every acute-equivalent corner angle `min(theta,pi-theta)` to [30,80] degrees.
Do not infer interior feature compliance from the boundary-variable bounds.
Require convex, nondegenerate panels before interpreting corner angles.

Use SLSQP with numerical derivatives, explicit bounds, objective divided by the
initial footprint, and dimensionless inequalities >= 0: `width/4-1`,
`length/3-1`, `1-area/16`. Defaults: maxiter 200, ftol 1e-9, eps 1e-6.
For each nonuniform flat feature v add `v/minimum-1`, `1-v/maximum` >= 0.
Supply all 259 inequalities (3 original + 128 edge + 128 corner margins);
shared panel edges may appear twice. Record every physical and normalized margin
and include feature violations in the archive and convergence history.
Independent feasibility tolerance is 1e-6 on normalized constraints and bounds;
bound margins divide by their interval widths. Geometry tolerance stays 1e-10.
Cache only exact parameter keys, retaining finite-difference perturbations.
Record expected geometry failures and give the solver finite failure values;
do not catch programming errors broadly. Preserve the initial point and actual
callback history, including increases, infeasible iterates, and duplicates.

Conventions: ideal zero-thickness rigid quadrilateral panels; cyclic face corners.
Always use `set_gamma(..., should_center=False)`. For each candidate, build its
reference frame from its flat last panel (row 3, column 3, zero based): corner 0
is the origin, x follows 0->1, y is orthogonalized toward corner 3, z=x cross y.
Reuse that frame for every folding state. Apply the same construction rule
across designs. Width/length are x/y extents; footprint is their enclosing
rectangle, including empty space, not panel union area or a rectangle minimized
over rotations. Verify endpoint coplanarity before interpreting the footprint.

The pinned engine in `third_party/RFFQMOrigami/` is unmodified. Preserve GPLv3,
attribution, and checksums. All engine integration belongs in the adapter,
including explicit marching/folding sigma-array conventions. The adapter's
equivalent half-angle atan2 relation fixes demonstrated endpoint cancellation
without changing the branch, endpoint, upstream code, or tolerance; see
`docs/Uniform-Miura-Baseline.md` before changing that arithmetic.
Its use for nonzero delta is checked against the original engine at representative
interior folding angles; preserve this check when extending the family.

Validate four edges and both diagonals against each flat seed, plus planarity,
with dimensionless tolerance 1e-10. Archive all valid evaluations numerically
feasible within tolerance, including the seed. Report the solver's returned
point and best feasible candidate separately. A feasible seed is not evidence
of convergence. Rebuild the selected candidate from scratch, check requirements
and bounds, and run the full 19-angle folding-path validation with exact endpoints.
Report solver success, feasibility, geometry validity, and improvement separately.
The optimization reports' collision status remains **not screened**; the standalone
diagnostic does not rewrite saved results. Geometry checks and finite sampling
do not certify continuous collision freedom, layer ordering, or manufacturability.
Make no global-optimum claim.

Use Python 3.12 in conda environment `origami`. From the repository root:

```sh
conda run -n origami python -m pip check
conda run -n origami python -m folding_demo
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m folding_demo.optimize
conda run -n origami python -m folding_demo.optimize_nonuniform
conda run -n origami python -m folding_demo.screen_collisions
conda run -n origami python -m folding_demo.benchmark
conda run -n origami python -m folding_demo.material_budget_sweep
conda run -n origami python -m folding_demo.deployment_window_study
conda run -n origami python -m pytest -q
```

Keep original demo artifacts under `outputs/`; optimization artifacts go under
`outputs/uniform_miura/`: JSON report, true callback CSV, convergence/comparison
figures, and NPZ coordinates/connectivity for initial and selected designs.
Nonuniform artifacts go separately under `outputs/nonuniform_miura/`; compare
the re-evaluated optimized uniform baseline with the selected nonuniform flat
crease patterns and folded footprints, and report the material tradeoff.
Record versions and counts. Failure reports must remain honest even when a
feasible archive fallback exists. Run focused regression/invariance/failure
tests and preserve vendored checksum tests when extending the implementation.

The collision diagnostic reads full-precision uniform `solver.returned_point`
and nonuniform `selected_feasible_candidate`, leaving both input reports read-only.
Use 361 equal samples from exact 0 through pi, including pi/2, and all 120 panel
pairs per state. Identify shared vertices/creases by original mesh IDs. Do not
skip neighboring panels. Flag interior crossings and positive-area coplanar
overlaps before pi; record unexpected point/edge contacts separately. Only exact
pi permits coplanar stacking. Scale tolerances to the flat mesh diameter, mark
numerical ambiguity inconclusive, and recheck flagged pairs nearby. Write separate
counts, events/failures, input hashes, and first-flag plots (if any) under
`outputs/collision_screen/`. See `docs/Sampled-Collision-Screen.md`. Limit every
conclusion to the sampled ideal zero-thickness states.

The standalone benchmark (`docs/Matched-Budget-Benchmark.md`) runs default
nonuniform SLSQP once and matches each random trial to its actual count of
distinct searched designs, including start, finite-difference probes, infeasible
points, and failed geometry. Exact cache keys determine distinctness; setup and
final verification are separate. Each trial uses default_rng seeds 0–19, the same
full-precision uniform start with delta=0 as its first evaluation, then independent
uniform box draws until the matched budget is filled. Keep material cap 16 and
all current constraints/tolerances. Rank searched numerically feasible candidates
by area, independently evaluate/path-validate/screen in order, and select the first
passing candidate under identical rules for both methods. Report no passing
candidate explicitly. Save settings, counts, solver status, selections, and times
under `outputs/benchmark/`, keeping earlier reports read-only. Plot best numerical
feasibility by distinct evaluation order, including the start, rather than callback
iterations; label screened final results separately. Preserve the original
callback history too. Never reuse a verification result across trials without
changing and documenting the experiment. Do not claim general superiority from
this single-start, fixed-budget empirical comparison.

The material-budget sweep (`docs/Material-Budget-Sweep.md`) varies only the cap:
the freshly measured sheet area of the saved uniform solver return, 10.75, 11,
11.5, and 16. Store the first value without rounding. Use the same five fixed
starts at every cap: saved uniform return; unit demo; saved angle minus/plus
5 degrees; and (1.10*a,0.90*b,alpha). Pair uniform starts with nonuniform delta=0.
Call `optimize_design` directly so the nonuniform convenience wrapper cannot
reset these starts. Do not use continuation, repair starts, or discard failures.
Enable `enforce_panel_limits=True` for both families, supplying the same 259
measured inequalities (uniform parameter bounds also imply its panel limits).
Keep all other requirements, bounds, gamma values and tolerances fixed.
Pool all search-feasible points from the five starts per family/cap and reuse
benchmark ranked independent verification. Preserve start/evaluation origins,
rejections, missing winners, and per-start numerical results separately from
screened winners. Save JSON, a five-row summary CSV, a 50-row per-start CSV, and
footprint-versus-cap plot under `outputs/material_budget_sweep/`. Preserve the
cap-16 benchmark as a read-only reference. Report signed cap/deployment margins
without rounding/clipping; active constraints use the declared normalized
feasibility tolerance. Explain initialization dependence and tolerance-level
differences instead of treating every solver success as the same optimum.

The deployment-window study (`docs/Deployment-Window-Study.md`) reads the
full-precision first cap and five starts from the saved material sweep. Compare
uniform delta=0 with nonuniform design-delta bounds +/-5, +/-10, +/-15 degrees.
For each, use activation-gamma windows centered on 90 degrees with half-widths
0, 3, 5 degrees: 60 planned solves, five starts per cell, no continuation. Keep
gamma (activation) and delta (crease design) distinct in names and labels.
`deployment_window_study.py` declares these settings and the relative 5e-6 guard:
cap*(1-guard), minimum spans*(1+guard). Keep all other bounds, panel limits,
SLSQP settings and tolerances. `deployment_gammas=None` preserves legacy behavior;
explicit grids impose separate width/length inequalities at every activation
sample (one nominal or five evenly spaced values, 259 or 267 inequalities).

Pool/rank across the five starts, rebuild candidates outside the cache, and
verify original span thresholds on 401 activation values (one for nominal).
Require nonnegative original signed material/span margins; continue reporting
1e-6 numerical feasibility independently for bounds/panels and guarded margins.
Retain raw angle-limit overshoots within that tolerance. Apply the common
19-state path validation and 361-state collision screen to dense-check finalists.
Record rejections, worst spans/activation values, and missing winners. Only if
no winner remains due to a missed dense deployment violation, add the worst
violating activation angle and run the same five starts once; track this
refinement separately from the 60 planned solves. Assess the old tight-cap
nominal winners over wider windows without redesign as a separate reference.
Save JSON, 12-cell summary, per-start results, nominal-reference CSV and plot
under `outputs/deployment_window_study/`. Pilot numbers are approximate sanity
checks only. Conclusions concern sampled hypothetical activation errors, not
continuous-window guarantees or a tolerance on a shared crease dihedral.
