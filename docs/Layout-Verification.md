# Panel-layout verification follow-up

This study uses the committed sweep at `2cece285a2c23b3ef00761ba875c7cca892fe98b`.
The runner checks the input CSV and JSON byte for byte against that commit and
records their SHA-256 hashes. The 12 missing layout, width, and activation
combinations are read from the summary CSV. Both families are rechecked.

The original 1048.379401448461 cm² material cap, 30 cm deployed length, panel
and parameter limits, last-panel frame, exact 180° folded-footprint objective,
and nonuniform delta bounds of ±15° apply. The activation requirements are
90° or sampled coverage from 85° to 95°.

## Search and verification

- Use three independently scrambled 4096-point Sobol sequences per layout and
  family. Reuse the measured reference shapes across widths, windows, and
  diagnostic objectives. Each sequence gets up to eight SLSQP starts under
  the existing sizing and ratio-quartile rules.
- From the committed report, try the nearest lower and higher widths within
  the same window and the closest width in the other window. From each
  neighbor, use its verified winner when available and the best geometry-valid
  callback by normalized constraint violation. The target is remeasured for
  every transfer. At the 4×4 widths present in the committed sweep, the
  committed winner is also a start. Each available paired uniform winner is
  rebuilt at delta=0 under the target nonuniform settings.
- Rank each seed and transfer group by the objective. Rebuild ranked candidates
  until one passes the original span and material thresholds, the 19-state
  geometry check, and the 361-state collision screen. Deployment thresholds
  are checked at 90° or on 401 samples. Choose the best verified candidate
  across groups. The 5×10⁻⁶ span and cap guards and the 10⁻⁶ normalized
  feasibility tolerance retain their prior roles. Raw signed margins are
  preserved in the CSV and report.
- For unresolved cases, use measured sheet area in both SLSQP and candidate
  ranking. A redundant ceiling of 5 normalized area units per panel lifts the
  original cap. Each valid panel divides into two triangles with adjacent
  panel edges at most 2 normalized lengths. Each triangle has area at most
  2 normalized area units, so the ceiling leaves room above the geometric
  bound. The best numerical return from the capped target is added as a
  diagnostic start. A diagnostic winner under the original cap receives a
  fresh original-cap check.
- For 4×4 at the original cap and 85°–95°, include a 40 cm control and widths
  42.5–45 cm at 0.25 cm spacing. Two additional continuation runs start from
  the committed 42.5 and 45 cm designs, respectively, and pass each verified
  outcome to the next tested width in the same direction. If a step yields
  no verified outcome, the last verified parameters seed the next step.
  The largest adjacent increase of at least 20% for each family triggers one
  refinement round at the three quarter-interval widths. The intermediate
  widths get independent starts and transfers from both verified brackets.

The outcomes apply to the tested shapes, search budgets, and sampled states
of the ideal zero-thickness model. Minimum material values are the smallest
verified areas found by the specified search.

## Results

All 24 original-cap searches, covering the 12 missing targets in both families,
ended without a numerically feasible candidate. All 24 produced verified
designs in the lifted-cap diagnostic. The smallest verified sheet area in each
case exceeded the original cap, so original-cap feasibility remains unresolved.
The table reports the smallest verified areas found, in cm².

| Layout | Width (cm) | Activation | Uniform | Nonuniform |
|---|---:|---|---:|---:|
| 4×6 | 42.5 | 85°–95° | 1055.79 | 1055.79 |
| 4×6 | 45 | 85°–95° | 1095.16 | 1089.40 |
| 4×6 | 50 | 90° | 1113.11 | 1113.11 |
| 4×6 | 50 | 85°–95° | 1160.35 | 1160.35 |
| 6×6 | 40 | 90° | 1163.61 | 1163.61 |
| 6×6 | 40 | 85°–95° | 1265.51 | 1265.51 |
| 6×6 | 42.5 | 90° | 1163.62 | 1163.62 |
| 6×6 | 42.5 | 85°–95° | 1265.51 | 1265.51 |
| 6×6 | 45 | 90° | 1168.66 | 1168.66 |
| 6×6 | 45 | 85°–95° | 1267.29 | 1267.29 |
| 6×6 | 50 | 90° | 1191.28 | 1191.28 |
| 6×6 | 50 | 85°–95° | 1286.55 | 1286.55 |

The closest case was 4×6 at 42.5 cm across the window, about 7.41 cm²
above the cap for both families. At 45 cm across the window the one-angle
design lowered the smallest verified 4×6 sheet area by 5.77 cm², to a
value still 41.02 cm² above the original cap. The 6×6 results exceeded the
cap by 115.23–238.17 cm². The minimum deployed length and panel-edge floor
were active in every diagnostic winner. Width was active for every 4×6
diagnostic and for the wider targets in 6×6.

The 4×4 footprint jump persisted after continuation and refinement. The
original 44.00–44.25 cm bracket narrowed to **44.1875–44.25 cm** for both
families. At 44.1875 cm the best verified design in both families used
delta=0, a=5.00 cm, b=18.38 cm, alpha=45.48°, and 1048.35 cm² of sheet.
Its footprint was 115.51 cm². At 44.25 cm, both best designs switched to
a>b and reached the material and both span limits. The uniform footprint was
457.64 cm² with a=14.41 cm, b=5.58 cm, and alpha=54.62°. The nonuniform
footprint was 439.60 cm² with a=14.30 cm, b=5.00 cm, alpha=55.81°, and
delta=1.82°. The difference is 3.94% of the uniform footprint. Worst
width and length were measured at 95° for both endpoints.

The downward continuation retained a distinct large-footprint branch.
At 42.5 cm it gave 431.01 cm² uniform and 411.88 cm² nonuniform,
while the upward continuation gave 115.40 and 113.62 cm². The uniform
upward run stayed on the compact branch through 44 cm. The nonuniform
upward run verified through 42.75 cm, and independent searches and paired
uniform candidates supplied the compact outcomes through 44.1875 cm.
This bracket describes the best verified results at the tested widths.

At the three shared committed widths (40, 42.5, and 45 cm), the largest
footprint revision was 0.00019%. Recomputed savings are 15.1371%, 1.5436%,
and 3.6062%, respectively. The follow-up used 2266 SLSQP starts. All 106 tests
passed, and the export audit checked 274 distinct finalist records for
geometry, signed margins, and sampled screen counts.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.layout_verification --workers 8
conda run --no-capture-output -n origami python -m pytest -q
```

Outputs are in [outputs/layout_verification](../outputs/layout_verification/).
The summary CSV reports one row per target and family, including the diagnostic
when applicable. The command also exports per-seed and per-start CSVs.
The retained JSON contains the search groups, numerical outcomes, ranked
checks, signed margins, transfer provenance, and continuation branches.
The width plot shows the verified
absolute footprints and both continuation searches.
