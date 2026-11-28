# Width–material study near the 4×4 footprint jump

The study reads the committed layout verification CSV at
`fceb9c705eb7fc9d250ebeea04fc34fad0bf349c` and records its SHA-256 hash.
The grid varies deployed width and sheet-area cap. Both families keep 4×4
panels, a 30 cm minimum deployed length, 85°–95° sampled activation, the
same panel limits, and the exact 180° folded rectangle in the last-panel
frame. The nonuniform family uses one boundary adjustment with delta in
[−15°, 15°].

## Methods

- Scale both boundary lengths of the saved uniform 44.1875 cm design by
  `44.25 * (1 + 5e-6) / saved_worst_width_cm`. Verify it at 1052 cm² with
  its original design angles and include it in the grid search.
- The shared grid uses widths of 44, 44.1875, 44.25, 44.5, 44.75, and
  45 cm, and caps of 1048.379401448461, 1050, 1052, 1060, 1075, and
  1090 cm². One 1024-point scrambled Sobol sequence per family supplies
  reference shapes for every cell. Use ratio-quartile selection for up to
  eight SLSQP starts. Add starts from the committed compact and large
  regions and the scaled reference.
- Sweep diagonally from smaller widths and caps. Each cell also starts
  from both verified regions at the preceding width with the same cap and
  at the preceding cap with the same width, when available. Transfer
  measurements and signed margins are recorded at the target. Pool ranked
  candidates by aspect ratio, with compact defined by a<b and large by
  a>b. Preserve both verified minima and rank across them for the overall
  winner. SLSQP region changes record the actual callback parameters and
  footprint, including infeasible iterates.
- Bisect tested brackets that separate an unresolved compact search and
  a verified compact design. Both families share any new tested cap.
  At each width, refine the wider remaining bracket to 0.5 cm² or until
  four extra caps have been spent. A recovery value is the smallest tested
  passing cap.
- Grid and trial finalists use the common rebuild, 401-point deployment,
  19-state path, and 361-state collision checks. The search guards span
  and cap by 5×10⁻⁶. Accepted finalists satisfy the original signed span and
  material thresholds, with panel and parameter margins checked at the
  saved normalized tolerance. Uniform winners are separately rebuilt at
  delta=0 for the nonuniform grid.

### Matched-budget trials

Each method has three seeds, 81201–81203, at each of the three requested
nonuniform cases. Both methods evaluate geometries in log(a/b), alpha,
and delta, and use the same analytic sizing and ratio-quartile selection.
Differential evolution uses best1bin, a population of 15 per coordinate,
the same reproducible seed sequence, and disabled polishing. Its score
prioritizes guarded feasibility, then footprint for feasible candidates
and normalized violation for infeasible candidates. The search stops
before the 2049th distinct reference geometry. Failed geometries count,
and exact cache hits draw from the existing measurement.

Both methods divide the 400-evaluation local maximum among the remaining
starts, carrying forward unused allocations. Exact parameter keys share
one local evaluation cache per trial. It counts invalid geometry, infeasible
points, and finite-difference probes. Budget stops retain the archive and
the callback history. Independent rebuilds and finalist checks are outside
these search counts. The grid results are comparison values and supply no
trial starts. Trial wall times were measured with concurrent study workers.

## Results

The scale factor was 1.001414622565438. The uniform design used
a=5.007073 cm, b=18.403927 cm, alpha=45.483759°, and delta=0.
The worst sampled spans were 44.250221 cm and 30.042559 cm. Sheet area
was 1051.321292 cm², leaving 0.678708 cm² under the 1052 cm² cap.
Its folded footprint was 115.841994 cm². It passed all three finalist checks.

Both families produced at least one verified design at all 36 shared
width/cap pairs and all eight extra pairs. They first recovered a compact
design at the same tested cap at each width. All values below are cm².

| Width (cm) | Lower tested cap without compact recovery | First tested cap with recovery | Increase over original cap |
|---:|---:|---:|---:|
| 44.00 | — | 1048.3794 | 0 |
| 44.1875 | — | 1048.3794 | 0 |
| 44.25 | 1048.3794 | 1048.7846 | 0.4052 |
| 44.50 | 1049.1897 | 1049.5949 | 1.2154 |
| 44.75 | 1050.5000 | 1051.0000 | 2.6206 |
| 45.00 | 1051.5000 | 1052.0000 | 3.6206 |

At 44.25 cm, the original-cap results were 457.6404 cm² uniform and
439.5966 cm² nonuniform. At the first passing cap both families folded to
115.5295 cm² using 1048.4932 cm² of sheet, with a=5 cm, b=18.4689 cm,
alpha=45.2052°, and delta=0. The worst width and length were active at 95°.
The 1050 cm² shared cap moved the footprint jump from 44.1875–44.25 cm to
44.50–44.75 cm. At 1052 cm² every tested width had a compact winner.
At 1075 cm² the 44.25 cm nonuniform footprint fell further to 98.1052 cm²
using 1070.5544 cm² of sheet and delta=10.3095°. The 80° corner limit
and 5 cm minimum edge were active for that result.

### Solver comparison results

Areas are cm². Best and median use verified outcomes.

| Width (cm) | Cap (cm²) | Method | Verified | Compact | Best | Median |
|---:|---:|---|---:|---:|---:|---:|
| 44.1875 | 1048.3794 | Sobol + SLSQP | 3/3 | 3/3 | 115.51499 | 115.51499 |
| 44.1875 | 1048.3794 | DE + SLSQP | 3/3 | 2/3 | 115.51494 | 115.51501 |
| 44.25 | 1048.3794 | Sobol + SLSQP | 3/3 | 0/3 | 439.59620 | 439.59667 |
| 44.25 | 1048.3794 | DE + SLSQP | 2/3 | 0/3 | 439.59664 | 439.59667 |
| 44.25 | 1052 | Sobol + SLSQP | 3/3 | 3/3 | 115.52954 | 115.52957 |
| 44.25 | 1052 | DE + SLSQP | 3/3 | 3/3 | 115.52956 | 115.52961 |

DE improved one best verified result by 0.000045 cm², at 44.1875 cm.
Its third seed there found the 438.59 cm² large design. The same seed
at 44.25 cm under the original cap finished without a guarded-feasible
candidate. All runs spent 2048 distinct exploration evaluations. Median
local evaluations by case were 228, 371, and 245 for Sobol, and 212,
370, and 191 for DE. Median wall times were about 13.9–14.4 s for Sobol
and 14.8–15.1 s for DE with concurrent workers.

The results concern the tested grids, search budgets, design family,
and sampled zero-thickness states. The unresolved lower cap at each
bracket records the outcome of that search. All 111 tests passed.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.width_material_study --workers 8
conda run --no-capture-output -n origami python -m pytest -q
```

See [grid summary](../outputs/width_material_study/grid_summary.csv),
[recovery brackets](../outputs/width_material_study/compact_recovery.csv),
[per-run solver results](../outputs/width_material_study/solver_runs.csv),
[solver summary](../outputs/width_material_study/solver_summary.csv), and
[full verification report](../outputs/width_material_study/report.json).
The [grid map](../outputs/width_material_study/width_material_map.png)
labels both regions and unresolved cells. The [44.25 cm cap curve](../outputs/width_material_study/footprint_at_44_25.png)
shows the verified footprints separately for each region.
