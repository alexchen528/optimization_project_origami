# Uniform-Miura baseline milestone

Status update (November 8, 2026): the controlled nonuniform angle milestone is
implemented in `Nonuniform-Miura-Milestone.md`. This document preserves the
original uniform baseline formulation and observations. The adapter arithmetic
described below has also been checked for the new nonzero-delta family against
the unchanged upstream engine at representative interior folding angles.

Implemented November 5, 2026 as a three-variable, single-start uniform Miura
baseline. Later studies extend it to [one adjustable angle](Nonuniform-Miura-Milestone.md),
[matched-budget search](Matched-Budget-Benchmark.md), and
[sampled collision screening](Sampled-Collision-Screen.md).

## Locked formulation

Use a fixed 4-by-4 mesh, upstream Miura branch, float64, and normalized units
(1 unit = 10 cm; 1 area unit = 100 cm²). Optimize `a`, `b`, and `alpha`, starting
at `(1,1,pi/3)`. Length bounds are `[0.5,2]`; angle bounds are `[pi/6,4*pi/9]`.
The objective is the enclosing x/y rectangle at **exactly gamma=pi**. At
gamma=pi/2 require width >= 4 and length >= 3. Sum of panel areas must be <= 16.
Gamma is the engine activation parameter, not a common crease dihedral.

`UniformMiuraConfig` in `folding_demo/config.py` is the authoritative settings
object. SLSQP minimizes area divided by initial area, using numerical derivatives
and inequalities `width/4-1`, `length/3-1`, `1-area/16` >= 0. Solver defaults are
maxiter 200, ftol 1e-9, eps 1e-6. Independent feasibility tolerance is 1e-6;
geometry tolerance is 1e-10. Normalize bound margins by bound interval width.

For each candidate, build one frame from its flat panel (3,3), using corner 0 as
origin, edge 0->1 as x, orthogonalized direction toward corner 3 as y, and x cross
y as z. Reuse it for all folding states; always disable upstream centering.
Endpoint coplanarity precedes footprint interpretation. Rectangle area includes
empty space. Material area sums panels and independently agrees with
`16*a*b*sin(alpha)`.

## Numerical endpoint diagnosis and adapter arithmetic

The unchanged upstream `calc_gamma2` evaluates Eq. 10 using `arccos(N/D)`.
For example, at alpha=70 degrees and gamma=1e-6, unit lengths gave scaled panel
planarity error about `3.66e-10`; at gamma=pi-1e-6 the error was about `1.09e-10`.
Interior states and the exact endpoints passed for that example. This loss of
precision near cosine ±1 becomes inconsistent along successive crease-angle
propagations, although the crease pattern is valid. Clipping an inverse-cosine
argument would not recover the lost small-angle information.

The integration adapter subclasses the pinned engine and overrides only its two
crease-angle propagation methods. Marching, rotations, connectivity, sigma
conventions, and folding traversal are unchanged. For local sector angles A,B,
local activation w, and branch sign s, write:

```text
C = cos(A-B) - s
D = cos(A+B) - s
t = tan(w/2)
N/D_upstream = (C - D*t²) / (C + D*t²)
```

For s=-1, use `c=abs(cos((A-B)/2))`, `d=abs(cos((A+B)/2))`;
for s=+1, use the corresponding absolute sines. Thus `d/c=sqrt(D/C)`
without subtraction near 1, and the equivalent signed angle is:

```text
sign((s*cos(B)-cos(A))*w) * 2*atan2(d*sin(abs(w)/2), c*cos(w/2))
```

This retains upstream's sign/branch and evaluates the requested gamma directly.
There is no pi-minus-epsilon substitution, inverse-cosine clipping, tolerance
relaxation, or upstream source edit. The adapter is intentionally scoped to
nondegenerate uniform Miura designs with 0 < alpha < pi/2. Tests compare entire
folds with the original engine away from endpoints, and validate exact and
near-endpoint states across length/angle bounds. Tested scaled planarity
residuals are now around 1e-15.

## Acceptance, provenance, and failure semantics

`evaluate_design` builds fresh geometry and checks flat/deployed/exact-folded
states with the independent geometry module. Expected geometry failures use
`GeometryError` and retain their stage/cause; unrelated errors propagate.
The solver receives finite objective/constraint failure values. Exact float64
cache keys preserve finite-difference steps. The feasible archive includes the
seed and all valid evaluations within the independent tolerance.

Selection takes the lowest footprint in this archive, then rebuilds that point
outside the cache and checks its exact measured requirements/bounds. Another
fresh model undergoes the existing 19-angle sampled-path validation, including
exact 0 and pi. Solver success, solver-return feasibility, selected acceptance,
and objective improvement are separate report fields. A solver failure remains
a failure even when the archive contains a feasible seed or improved candidate.
If no feasible candidate exists, selection is null. If geometry failures prevent
progress beyond the seed, the report explicitly says so.

The CSV contains the initial point and each actual callback, including duplicate
last iterates, infeasible steps, and increases. It excludes line-search points
and derivative probes from iteration history; probes can still enter the archive.
Counts distinguish cached requests, unique evaluations, failures, and independent
final evaluation/path validation. Elapsed time covers solve and validation,
excluding plot/export time. NPZ files preserve coordinates, cyclic connectivity,
parameters, exact states, and world frame metadata.

The observed default run converged, independently accepted its selected point,
and reduced folded area from 2.598076211 to 1.099470983 (57.68%). The selected
probe has a normalized deployed-length violation of 7.54e-8; SLSQP's returned
point has deployed length 3.000000000001. Both are reported unchanged. These
measurements are observations, not targets or assertions of a particular optimum.

Collision status is **not screened**. Valid sampled geometry establishes neither
continuous collision freedom nor layer ordering or finite-thickness feasibility.
This is a local optimized uniform baseline, not a global-optimum certificate or
the project's eventual nonuniform comparison.

## Early integration check

The superseded proposal and scope plan established the objective as minimum
fully folded package area under deployed-span and sheet-area limits. The
initial engine preflight covered two uniform meshes (4×4 and 6×6) and 20
slightly perturbed 4×4 designs at 31 interior states each. It observed maximum
relative panel-distance change of about `1.03e-14` and a maximum absolute
panel scalar triple product of about `1.35e-14` in unit-scale geometry.
A separate three-variable SLSQP probe with relaxed requirements converged
in three iterations and 12 geometry evaluations. These preflight results
established integration feasibility. The later baseline and audit supply
the reported optimization comparisons.

The initial integration review also identified different marching and folding
sigma-array shapes, and found that automatic recentering could orient a fully
folded panel plane edge-on to world XY. The adapter handles the array convention
and uses the fixed anchor frame. See [upstream attribution](../third_party/RFFQMOrigami/UPSTREAM.md).
