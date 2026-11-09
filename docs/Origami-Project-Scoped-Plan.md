# Folded-footprint optimization: scoped one-month plan

Prepared for Alex Chen, 18-661 Optimization, November 1, 2026.

Latest implementation update: sampled collision diagnostics, the matched-budget
SLSQP/uniform-random benchmark at cap 16, and a five-cap/five-start material-budget
sweep are complete. See `Sampled-Collision-Screen.md`, `Matched-Budget-Benchmark.md`,
and `Material-Budget-Sweep.md`. Broader experiments remain future work; the dated
milestone notes below preserve the original progression.

Milestone update (November 8, 2026): one controlled nonuniform boundary-angle
adjustment is implemented and compared with the re-evaluated optimized uniform
solver return; see `Nonuniform-Miura-Milestone.md`. Random-search comparisons,
multiple budgets/starts, and sampled collision screening remain later work.

Milestone update (November 5, 2026): the folding demo and optimized uniform-Miura
baseline are implemented. The current three-variable formulation, numerical
endpoint adaptation, validation, and acceptance rules are recorded in
`Uniform-Miura-Baseline.md` and `folding_demo/config.py`. This original plan also
describes later work; nonuniform patterns, random-search comparisons, multiple
budgets/starts, and collision screening remain subsequent milestones.

## Verdict

Feasible as a one-month MS course project if it reuses a folding engine, fixes mesh topology and panel count, and optimizes a small structured family. An unrestricted RFFQM generator, a new folding engine, certified collision avoidance, and a global optimum are outside this plan.

The objective is minimum folded package area. The proposal's equation is correct; the prose saying minimum initial sheet area was a mistake.

## Research question and contribution

Can a small family of nonuniform RFFQM designs achieve a smaller folded footprint than an optimized uniform Miura design while meeting the same deployed width, deployed length, and material-area requirements?

A useful outcome includes a negative result, provided it is supported by fair comparisons and analysis. Improvement is not guaranteed. This is an application of an existing optimization method, not a proposal for a new solver.

Packing optimization already appears in origami literature. In week 1, verify the specific distinction of the chosen nonuniform parameterization and constraints against related work. Do not claim the general concept of origami packaging optimization is new. The course requires more than pure reproduction at MS level; a Miura-only calculation is a pipeline checkpoint, not automatically a sufficient final contribution.

## Relation to the cited paper

Dang et al. (2021 preprint / 2022 journal paper) supply a marching-based parameterization and a surface inverse-design workflow. Sections 2.1-2.2 explain compatible boundary data, folding motion, and fixing the mountain-valley assignment for continuous optimization. Their main experiments optimize surface approximation. Appendix E uses MATLAB fmincon with SQP and finite differences. Their two surface-fitting stages and registration are not required for this packaging objective.

The foundational Feng et al. paper explicitly excludes global invertibility from its treatment (Introduction, footnote 1). Thus, compatible rigid folding kinematics are not a certificate against global self-intersection. Retain separate numerical collision screening.

Sources:

- Dang et al.: https://arxiv.org/pdf/2008.02349
- Feng et al.: https://arxiv.org/pdf/2003.12896
- Related packing optimization, Fossati (2022), abstract: https://www.politesi.polimi.it/handle/10589/196692

## Locked starting scope

| Item | Decision |
|---|---|
| Engine | Reuse AlonSardas/RFFQMOrigami core through a small adapter |
| Geometry | One fixed 4-by-4 panel mesh initially |
| Folding topology | Fix mountain-valley assignments; no discrete family search |
| Variables | About 5-8 total: base lengths/angle plus a few grouped boundary perturbations |
| Material | Ideal rigid panels with zero thickness |
| Deployed state | One prescribed activation angle shared by all comparisons |
| Folded state | Fully flat-folded configuration if endpoint validation passes; do not silently substitute a partial fold |
| Objective | Area of an enclosing 2D rectangle in a declared reference frame in the folded plane |
| Constraints | Minimum deployed projected width and length; maximum sum of panel areas; positive nondegenerate geometry; compatible marching input |
| Optimizer | A tested SQP implementation, initially SciPy SLSQP with finite differences |
| Starts | A small fixed set of reproducible feasible starts |
| Experiments | Three feasible material budgets; fixed deployed requirements |
| Collision treatment | Sampled-path numerical screening of retained candidates, with refinement where needed |
| Smoothing | Deferred until a reproducible numerical difficulty justifies it |

Choose numerical dimension requirements from an independently validated feasible seed so at least one baseline is available. Bound lengths and angles away from degeneracy. Verify that the deployed-size metric represents the intended coverage; enclosing dimensions alone do not guarantee a completely filled rectangle.

Disable automatic recentering for objective calculations. Keep a declared anchor panel and reference axes, or explicitly construct an equivalent frame from a nondegenerate panel. A rendered view or arbitrary world-plane projection is not a footprint measurement. Use the same measurement rule for every method.

## Feasibility strategy

Start with a known compatible Miura seed. Perturb a few boundary coefficients, then run marching to construct the mesh. Treat incompatible, nonfinite, or degenerate outputs as failed candidates. A large failure penalty can follow the cited paper's numerical practice, but a constant penalty is not a convergence guarantee. Keep all validated feasible candidates in an archive; never substitute the solver's success flag for direct constraint evaluation.

First validate uniform Miura optimization. Then add a few nonuniform boundary variations. If varying angles causes persistent compatibility failures, freeze the sector angles and optimize a few grouped boundary lengths instead. This is the preferred scope-preserving fallback before changing engines or adding smoothing.

Keep numerical kinematic validity separate from collision status. Use a tested panel/triangle intersection check on sampled interior path states and screen the flat reference pattern. Normal shared edges and vertices are allowed; coplanar stacking in the fully folded endpoint requires a separate contact convention. Do not reject every touching pair. Refine suspicious intervals. Finite sampling and endpoint contact checks are not a certificate for continuous nonpenetration, valid layer ordering, or finite-thickness manufacturability.

Collision screening can initially be applied to the candidate archive rather than differentiated inside SQP. The best candidate that survives all required checks is the reported result. If most optimized candidates fail, reduce perturbation bounds before expanding the collision formulation. A baseline must undergo the same screening.

## Approved comparisons

| Method | Purpose |
|---|---|
| Initial feasible uniform Miura | Improvement from the initial design |
| Optimized uniform Miura | Benefit, if any, of nonuniform design freedom |
| Random search over the same structured family | Benefit, if any, of SQP over sampling |
| SQP over the structured nonuniform family | Proposed method |

Use the same mesh, prescribed states, bounds where applicable, requirements, material budget, and collision acceptance rules. Match random search to the actual geometry-evaluation budget of SQP, counting failed attempts. Report wall time separately because evaluation cost and collision work can differ. Use fixed seeds and record all starts.

Report folded area, deployed dimensions, material area, maximum constraint violation, geometry evaluations, wall time, collision-screening settings/status, and variation across starts. Solver failure and infeasibility are results worth reporting. Do not claim a global optimum or state-of-the-art superiority.

## Repository assessment and evidence

Repository: https://github.com/AlonSardas/RFFQMOrigami

Assessed commit: `9a9566f0fb0f636c02ac07138a07fa027c78a133`.

Inspected the README, setup file, marching implementation, folding implementation, quadrangle array, and supporting linear algebra/plotting code. The core explicitly cites the Feng et al. marching paper. This is a third-party implementation, not established as the original authors' released code. Preserve attribution and upstream license when integrating it.

An assessment loaded the unmodified numerical core directly from source using Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, and Matplotlib 3.10.8. It was not a full-package installation test, Mac GUI test, or validation of every repository feature.

- Two uniform designs: 4-by-4 and 6-by-6 panels.
- Twenty additional 4-by-4 designs with small random boundary angle and length variations.
- Thirty-one interior activation states per design: 682 total.
- All generated finite coordinates, with no captured interior runtime warnings.
- Maximum relative change among all six vertex-pair distances in each panel: about `1.03e-14`.
- Maximum absolute panel scalar triple product: about `1.35e-14` in unit-scale test geometry.
- Repeating an activation angle after an intervening fold reproduced its coordinates within `1e-12` absolute tolerance.
- Negative length and negative angle examples were rejected.
- Selected zero-angle and pi-angle endpoint cases returned finite coordinates.
- Median fold call was about 0.74 ms in this environment; this is not a laptop performance guarantee.

A separate three-variable uniform-Miura SLSQP integration probe converged in 3 iterations and 12 geometry evaluations. It used deployed size minima at 90% of the seed dimensions and material cap at 110% of seed material area. Its final relative geometric constraint residual was about `2.3e-11`. This only establishes that the engine can participate in a small constrained solve. It is not a final project benchmark, novelty demonstration, or collision-free result.

Identified integration issues:

1. `QuadrangleArray.is_valid` checks panel planarity; it does not test global collisions or all rigidity invariants.
2. At fully folded uniform Miura endpoints, automatic recentering can rotate the plane edge-on to world XY. This yields a nearly zero XY extent despite a nonzero footprint. Use `should_center=False` and a declared frame.
3. Sigma-array shape conventions differ between the marching and folding constructors; a small adapter must handle them explicitly.
4. Numerical endpoint and inverse-trigonometric behavior still need validation across the actual optimization bounds. Reject real invalidity; only correct documented floating-point overshoot within tolerance.

Verdict: suitable as the folding/geometry component, with a small adapter and independent checks. It does not supply this project's optimization, footprint measurements, experiment runner, or collision screening. These are the remaining project components. There is no present reason to replace the core or write a general folding engine from scratch.

## Four-week schedule and stopping rules

| Week | Deliverable and stopping rule |
|---|---|
| 1 | Repository, exact formulation, targeted related-work check, working engine adapter, independent geometry checks, and one feasible seed. Keep the engine investigation to the first few days. |
| 2 | Working uniform-Miura SQP baseline and small nonuniform parameterization. By day 14, keep the stable parameterization and stop adding design variables. |
| 3 | Sampled collision screening, approved comparisons, and three-budget experiments. Save reproducible configurations and results. |
| 4 | Freeze features, analyze results, write the report, and prepare one folding animation and the lightning talk. |

Full engine development, general topology search, global collision proofs, finite-thickness mechanics, automatic differentiation rewrites, and smoothing/continuation are outside the initial commitment. A modest result with clear feasibility evidence and honest limitations is preferable to an unfinished general system.
