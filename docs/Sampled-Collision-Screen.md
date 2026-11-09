# Sampled self-collision diagnostic of the two saved designs

This is standalone post-optimization analysis. It changes no design variables,
optimization objectives, feasibility requirements, saved optimization reports,
or upstream source. It uses the existing `MiuraDemo` adapter and cyclic panel
connectivity to reconstruct these exact inputs:

- Uniform: `solver.returned_point.parameters` from `outputs/uniform_miura/report.json`.
- Nonuniform: `selected_feasible_candidate.parameters` from
  `outputs/nonuniform_miura/report.json`, the candidate behind the 5.80% improvement.

Parameters are read at full float64 precision, without degree conversion or
rounding. Source SHA-256 hashes, selected JSON paths, and byte-for-byte unchanged
checks are included in the new diagnostic report. The command refuses to write
its `report.json` over either source report.

## Sampling, geometry, and topology

Both designs use the same array `linspace(0,pi,361)`: a 0.5-degree activation
increment, exact endpoints, and gamma=pi/2 at index 180. Gamma is the engine
activation parameter, not a common dihedral. Every successful folded state first
passes the existing independent rigidity/planarity checks. Then all 120 unordered
pairs of the 16 panels are checked, including every neighboring pair.

The kernel in `folding_demo/collisions.py` works directly with convex planar
quadrilaterals. Convexity is checked on the flat panels and preserved by their
validated rigid folding. A padded axis-aligned bounding box can reject separated
pairs. Remaining noncoplanar pairs are intersected with one another's planes;
the resulting sections are intervals on the planes' common line. Their overlap
gives intersection witnesses. Positive-length overlap strictly inside both
panels is an `interior_crossing`. Boundary-only intersections become unexpected
edge/point contacts unless confined to allowed original shared features.

Coplanar pairs are projected into an orthonormal panel frame and intersected by
convex [Sutherland-Hodgman polygon clipping](https://juliageometry.github.io/MeshesDocs/dev/algorithms/clipping/#Sutherland-Hodgman).
Positive intersection area before pi is `coplanar_overlap`. Area-based
classification precedes shared-feature contact filtering, so a neighboring panel
that overlaps beyond its shared crease is not exempt. Degenerate clipping
results and polygon half-space tests retain edge/point contacts as well.

Common vertices are identified only by original mesh IDs. A shared crease must
be a consecutive edge in both cyclic faces. Coincident coordinates with different
IDs do not establish a shared feature. Intersections must be confined to the
union of actual shared vertices/creases to be allowed; neighbors are not skipped.
The shared-vertex crossing test explicitly verifies this distinction.

At **exactly gamma=pi**, positive-area coplanar intersection is recorded as
`allowed_endpoint_stacking`, consistent with the ideal zero-thickness model.
This exception uses exact equality, not an `isclose` neighborhood. Every earlier
sample uses the regular collision rules. Unexpected edge/point contacts and
noncoplanar crossings are not silently exempted at the endpoint.

## Tolerances and inconclusive cases

Let L be the maximum Euclidean distance between any two flat mesh vertices.
Use the same fixed L for every state of each design. The nominal length tolerance
is `1e-9*L`; the normal-cross-product threshold is `1e-9` (dimensionless, acting
as a small-angle threshold). Definite positive overlap area must exceed
`4e-9*L²`. These collision thresholds are separate from the existing geometry
validation tolerance of 1e-10.

Potentially contacting pairs are reclassified at 0.1x, 1x, and 10x the collision
tolerance. An expanded bounding-box rejection uses the largest tolerance.
Classification changes become `inconclusive`; no favorable tolerance result is
chosen selectively. Numerically near-coplanar planes, short intersection segments,
small positive overlaps, and small gaps also become inconclusive when their
geometry cannot be resolved reliably. The roundoff threshold is
`256*float64_epsilon*L` (approximately `5.68e-14*L`), used to recognize exact shared
features and exact coplanarity despite arithmetic noise. Positive tiny areas
that cannot be explained by shared-feature roundoff remain inconclusive.

For every unexpected or inconclusive primary event, the same pair is checked
again at gamma +/- `(pi/360)/10` (0.05 degrees), when in [0,pi]. Geometry is rebuilt
at those nearby states. These targeted additional probes do not replace or alter
the 361 primary samples, and their counts are separate. Primary flags are retained
even when nearby probes are clear. A collision found only at a nearby probe is
visible in the overall status, as are ambiguity or folding failures in rechecks.

## Actual saved-design results

| Primary-sample outcome | Uniform solver return | Selected nonuniform |
|---|---:|---:|
| Requested states | 361 | 361 |
| Pair sweeps completed | 361 | 361 |
| States checked conclusively | 361 | 361 |
| Unordered panel-pair checks | 43,320 | 43,320 |
| Disjoint | 28,080 | 28,080 |
| Allowed shared-edge contact | 8,640 | 8,640 |
| Allowed shared-vertex contact | 6,480 | 6,480 |
| Allowed positive-area stacking at exact pi | 120 | 120 |
| Noncoplanar interior crossing | 0 | 0 |
| Positive-area coplanar overlap before pi | 0 | 0 |
| Unexpected edge contact | 0 | 0 |
| Unexpected point contact | 0 | 0 |
| Inconclusive pair checks | 0 | 0 |
| Failed fold/geometry states | 0 | 0 |

Every pre-endpoint state has 78 disjoint pairs, 24 permitted crease contacts,
and 18 permitted vertex contacts. At exact pi all 120 pairs have positive-area
coplanar stacking. Neither design produced a flag, so no nearby event probes or
first-flag images were needed in this run.

L is approximately 5.610480 for uniform and 5.870214 for nonuniform, giving
nominal length tolerances about 5.61e-9 and 5.87e-9 length units. The reconstructed
folded areas are 1.099471052217147 and 1.035691857299616. Thus **the 5.800898% area
reduction survives this screen of the sampled zero-thickness states**. Both
input reports were byte-for-byte unchanged. This result does not establish
continuous-path collision freedom, realizable layer ordering, finite-thickness
manufacturability, or behavior between the samples.

## Command, output, and verification

```sh
conda run -n origami python -m folding_demo.screen_collisions
conda run -n origami python -m pytest -q
```

Uses only existing NumPy and Matplotlib dependencies. CLI options are
`--uniform-report`, `--nonuniform-report`, and `--output-dir`; the primary
361-state grid and tolerances are declared in the two new modules. Output is
`outputs/collision_screen/report.json`. Per-design fields distinguish completed
pair sweeps, conclusive states, clean states, primary event counts, nearby probe
counts, failures, and overall status. A conclusive state can contain a definite
collision; "conclusive" does not mean "clear".

For unexpected/inconclusive events the JSON stores sample index, exact gamma,
zero-based row-major panel IDs/row-column locations, shared original IDs,
classification, witnesses/metrics, tolerance classifications, and nearby checks.
A first-flag PNG, when needed, shows the two panels in mesh context and close-up,
with panel/vertex labels. Failed folds are explicit state records and make the
result inconclusive; expected geometry errors are caught without concealing
programming errors. A successful CLI execution means a diagnostic was written;
acceptance/findings are recorded in its status fields and printed summary.

The 69-test suite includes all earlier optimization tests and focused tests for
disjoint pairs, clear crossings, permitted shared edges/vertices, a shared-vertex
crossing beyond that vertex, unexpected touches, neighboring coplanar overlap,
exact-endpoint-only stacking, tolerance ambiguity, rotation/scaling/winding,
failed folds, nearby rechecks including recheck-only collisions, read-only input
selection, and flagged-panel plotting. No continuous collision certificate is claimed.
