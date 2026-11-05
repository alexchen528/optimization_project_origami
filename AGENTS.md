# Origami optimization course project

Read `docs/` before changing the formulation. The current milestone implements
the optimized uniform-Miura baseline on a fixed 4x4 quadrilateral-panel mesh.
Nonuniform patterns, random-search comparisons, and collision screening come
later. Keep code small and readable for an MS optimization student.

Optimize uniform left-boundary length `a`, bottom-boundary length `b`, and base
sector angle `alpha` passed to `create_miura_angles`, retaining the Miura branch.
Initial `(a,b,alpha)=(1,1,pi/3)`; length bounds `[0.5,2]`, angle bounds `[30,80]`
degrees. Keep requirements, bounds, initial guess, units, and solver settings in
`folding_demo/config.py:UniformMiuraConfig`. All calculations use float64 and
radians in normalized units: 1 length unit = 10 cm; 1 area unit = 100 cm².

Minimize the fully folded enclosing projected rectangle area at exactly
`gamma=pi`, with deployed width >= 4 and length >= 3 at `gamma=pi/2`, and material
area <= 16. Upstream `gamma` is an activation parameter, not every crease's
dihedral angle. Never replace pi with a partial fold. Material area sums panels;
cross-check it against `16*a*b*sin(alpha)` for this uniform family.

Use SLSQP with numerical derivatives, explicit bounds, objective divided by the
initial footprint, and dimensionless inequalities >= 0: `width/4-1`,
`length/3-1`, `1-area/16`. Defaults: maxiter 200, ftol 1e-9, eps 1e-6.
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

Validate four edges and both diagonals against each flat seed, plus planarity,
with dimensionless tolerance 1e-10. Archive all valid evaluations numerically
feasible within tolerance, including the seed. Report the solver's returned
point and best feasible candidate separately. A feasible seed is not evidence
of convergence. Rebuild the selected candidate from scratch, check requirements
and bounds, and run the full 19-angle folding-path validation with exact endpoints.
Report solver success, feasibility, geometry validity, and improvement separately.
Collision status is **not screened**; geometry checks do not certify collision
freedom, layer ordering, or manufacturability. Make no global-optimum claim.

Use Python 3.12 in conda environment `origami`. From the repository root:

```sh
conda run -n origami python -m pip check
conda run -n origami python -m folding_demo
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m folding_demo.optimize
conda run -n origami python -m pytest -q
```

Keep original demo artifacts under `outputs/`; optimization artifacts go under
`outputs/uniform_miura/`: JSON report, true callback CSV, convergence/comparison
figures, and NPZ coordinates/connectivity for initial and selected designs.
Record versions and counts. Failure reports must remain honest even when a
feasible archive fallback exists. Run focused regression/invariance/failure
tests and preserve vendored checksum tests when extending the implementation.
