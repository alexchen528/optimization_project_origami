# One controlled nonuniform boundary-angle adjustment

Post-optimization update: a separate 361-state collision diagnostic of the saved
uniform solver return and this milestone's selected nonuniform candidate found
no flagged events in either design. The 5.80% gain survives those sampled states;
see `Sampled-Collision-Screen.md` and `outputs/collision_screen/report.json`.
The optimization reports remain read-only historical inputs with their original
collision-status fields; no continuous-path or layer-order certificate is implied.

Implemented November 8, 2026. Research question: can one boundary-sector-angle
adjustment reduce folded enclosing rectangle area relative to optimized uniform
Miura, under the same deployed-size and material-area requirements?

## Parameterization and shared requirements

Retain 4x4 quadrilateral panels and the Miura marching/folding branch. The four
variables are `a,b` in [0.5,2], `alpha` in [30,80] degrees, and `delta` in [-5,+5]
degrees. Calculations use float64, radians, and normalized units (1 length unit
= 10 cm; 1 area unit = 100 cm²). Generate fresh angle arrays using
`create_miura_angles`, then add delta to **both entries of bottom column 1**:

```python
angles_bottom[:, 1] += delta
```

Do not change any other boundary angle directly. Marching determines interior
lengths/angles. Delta=0 reproduces uniform geometry. Reject incompatible marching
or changed interior sigmas; retain explicit 5x5 marching/6x6 folding conventions.
The vendored engine, license, attribution, and source checksums remain intact.

The objective is enclosing rectangle area at exactly gamma=pi, divided by the
re-evaluated uniform baseline area. At gamma=pi/2 require deployed width >=4,
length >=3, and total material area <=16. Gamma remains the engine activation
parameter, not a common crease dihedral. For each candidate construct its frame
from its flat last panel by the established origin/x/y/z rule and reuse that
frame for every folding state. All folding disables automatic centering.

## Resulting-mesh constraints and independent measurements

Constrain all four edges of all 16 resulting flat panels to [0.5,2]. At every
cyclic panel corner calculate the actual interior angle theta from adjacent
edge vectors using atan2 of cross-product norm and dot product. Check convexity
before using `q=min(theta,pi-theta)` and constrain q to [30,80] degrees.
The parameter bounds alone do not enforce these interior limits.

Each feature contributes two dimensionless SLSQP inequalities:
`v/minimum-1 >=0` and `1-v/maximum >=0`. Together with the three original
requirements this gives 259 margins. Repeated shared edges are intentional;
the report identifies panel/edge and panel/corner indices explicitly. Physical
edge margins use length units; physical angle margins use radians.

Material area is the geometric sum of 3D panel triangle areas. Cross-check it
against a separate shoelace calculation on each flat panel polygon. At delta=0,
also check `16*a*b*sin(alpha)`; at nonzero delta the uniform proxy is not used
and its report value is null. Full edge/corner arrays, feature extrema, physical
and normalized margins, material cross-check residuals, and active margins are
saved in the JSON report.

## Initialization, solver, and acceptance

The new command reads `solver.returned_point.parameters` at full precision from
`outputs/uniform_miura/report.json`. It re-evaluates that geometry, including mesh
features and the 19-state path, before using it as the baseline/start with delta=0.
Saved measurements and the uniform archive selection are not substituted for
this current evaluation. A missing or unsuccessful/infeasible baseline is an
explicit failure requiring a valid uniform run.

The shared runner uses SLSQP, numerical derivatives, explicit bounds, maxiter=200,
ftol=1e-9, and eps=1e-6. Geometry tolerance stays 1e-10. Independent feasibility
tolerance stays 1e-6 for normalized original/feature inequalities and bounds;
bound margins divide by each bound interval. Exact cache keys preserve delta
finite-difference probes. Expected invalid geometry retains its cause and gets
finite failure values of the correct constraint-vector size. Programming errors
propagate. The seed and all valid, numerically feasible probes/iterates enter the
archive. Solver return and best feasible archive candidate remain separate.

Rebuild the selected candidate outside the cache, remeasure requirements,
features and bounds, and run all 19 folding-path samples including exact 0 and
pi. For nonzero delta, additionally compare the adapted stable engine with the
unchanged upstream engine at gamma=0.15, 0.7, pi/2, and 2.8. Normalize maximum
coordinate disagreement by the longest flat panel diagonal and use the existing
1e-10 geometry tolerance. This checks retention of the branch away from the
ill-conditioned arccos endpoints without replacing the exact endpoint check.

## Observed result

The default run reported SLSQP success in 9 iterations and 45 unique design
evaluations, with zero geometry failures. Counts and values are observations,
not fixed targets or a certificate of a global optimum.

| Measurement | Uniform solver return, re-evaluated | Selected nonuniform archive point |
|---|---:|---:|
| a | 0.500000000 | 0.514475634 |
| b | 1.534351790 | 1.426593395 |
| alpha (degrees) | 58.659327543 | 69.401852971 |
| delta (degrees) | 0 | 5 |
| Deployed width | 4.564015862 | 5.139118592 |
| Deployed length | 3.000000000 | 2.999997665 |
| Material area | 10.483794014 | 11.351147224 |
| Folded area | 1.099471052 | 1.035691857 |
| Min/max flat edge length | 0.500000 / 1.534352 | 0.500000047 / 1.612809524 |
| Min/max acute corner (degrees) | 58.659328 / 58.659328 | 69.401853 / 74.401853 |

Footprint decreases by 0.063779195 area units (5.80%), while material usage
increases by 0.867353210 area units (8.27%). Both use the same material cap 16.
Active constraints are deployed length, delta's +5-degree upper bound, and the
0.5 lower limit on four interior mesh edges at vertex-grid column 2 (eight
panel-edge incidences). No corner feature limit or other parameter bound is active.

The selected archive point is an alpha finite-difference probe with maximum
normalized violation 7.78e-7, within the stated independent 1e-6 tolerance. Its
raw deployed-length shortfall is about 2.33e-6 units. The solver return is saved
separately: a=0.514475868, b=1.426587210, alpha=69.401528073 degrees, delta nearly
5 degrees, area=1.035692560, deployed length=2.999999999785, and maximum normalized
violation 7.16e-11. Report all residuals unchanged rather than clipping them to zero.

The selected design passed independent feasibility, edge/corner limits, material
cross-checks, and the exact-endpoint 19-state folding validation. Maximum
rigidity/planarity residual was below 6.5e-15. Its four interior engine comparisons
passed, with maximum scaled coordinate disagreement about 7.3e-15.

## Commands, outputs, and remaining scope

```sh
conda run -n origami python -m folding_demo.optimize
conda run -n origami python -m folding_demo.optimize_nonuniform
conda run -n origami python -m pytest -q
```

The uniform command is only needed to generate/refresh its baseline report.
The nonuniform command leaves `outputs/uniform_miura/` unchanged and writes JSON,
true callback CSV, convergence plot, a flat-crease/folded-footprint comparison
with material labels, and initial/selected NPZ coordinate/connectivity files to
`outputs/nonuniform_miura/`. CLI overrides are `--uniform-report`, `--output-dir`,
`--maxiter`, `--ftol`, and `--eps`. All other settings live in
`folding_demo/config.py:NonuniformMiuraConfig`. Tests cover uniform equivalence,
nonzero folding/upstream agreement, interior limits independent of variable
bounds, margin signs, polygon areas, exact caching, final acceptance, export,
and failure reporting without asserting a particular optimum or iteration count.

Collision status is **not screened**. These numerical checks do not establish
continuous-path collision freedom, layer ordering, finite-thickness feasibility,
or filled deployed coverage. This is a single-start local comparison under a
common cap, not an equal-material comparison or global-optimum claim. Random
search, sampled collision screening, and broader experiments remain later work.
