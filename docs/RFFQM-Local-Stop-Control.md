# Fixed stowage boxes under local hinge control

**Yes. T2 recovers the smaller verified box at a 3° local stopping tolerance.** Controlling hinge 21–22 or 26–27 on the T2 fallback design gives a **69.565752 cm²** fixed XY footprint at **0.291692 cm** high. The smallest verified A box, from the saved design under perimeter control, is **75.828225 cm²** at **1.187364 cm** high. T2 saves **6.262473 cm²**, or **8.26%**, at the same local tolerance.

![Fixed box height versus allowed local stopping error. The second panel shows the perimeter-control height brackets.](../outputs/rffqm_stop_control/height_vs_local_tolerance.png)

## Fixed boxes at 3° local stopping tolerance

| Design | Control and tied perimeter hinges | Earliest engine input | Fixed box X × Y × Z (cm) | XY (cm²) | Signed 4 cm margin (cm) |
|---|---|---:|---:|---:|---:|
| A saved | Input 7–8 | 177° | 13.6993 × 5.9563 × 6.5333 | 81.59643 | −2.53330 |
| A saved | 4–11, 25–32 | 179.461622° | 13.3359 × 5.6860 × 1.1874 | 75.82822 | +2.81264 |
| A redesigned | Input 7–8 | 177° | 15.7677 × 6.0392 × 3.9807 | 95.22407 | +0.01933 |
| A redesigned | 2–9, 23–30 | 179.221668° | 15.7562 × 6.0129 × 1.0380 | 94.74074 | +2.96202 |
| T2 saved | Input 7–8 | 177° | 12.5407 × 11.2539 × 10.7476 | 141.13280 | −6.74761 |
| T2 saved | 21–22, 26–27 | 179.999641465° | 12.4403 × 5.5920 × 0.2917 | 69.56627 | +3.70831 |
| T2 fallback | Input 7–8 | 177° | 12.5407 × 11.2539 × 10.7476 | 141.13225 | −6.74758 |
| T2 fallback | 21–22, 26–27 | 179.999641181° | 12.4403 × 5.5920 × 0.2917 | 69.56575 | +3.70831 |

The slowest hinge anywhere ties the slowest perimeter group in all four designs. For A saved, interior hinges 11–18 and 18–25 join the tie. For A redesigned, the interior ties are 9–16 and 16–23. For both T2 designs, all six row-3 hinges from 21–22 through 26–27 tie. The two T2 perimeter endpoints are vertices 21 and 27, at grid positions (3,0) and (3,6).

Panel and vertex IDs are zero-based.

| Fixed box face | Leading A under perimeter control | Leading T2 under perimeter control |
|---|---|---|
| X minimum | Panels 18, 19 at 179.461622° | Panels 18, 19 at 179.999641181° |
| X maximum | Panels 3, 4 at 180° | Panels 3, 4 at 180° |
| Y minimum | Panels 14, 15, 20, 21 at 179.461622° | Panels 12, 18 at 179.999641181° |
| Y maximum | Panels 21, 22 at 180° | Anchor panel 23 throughout |
| Z minimum | Panel 0 at 179.461622° | Panels 3, 4 at 179.999641181° |
| Z maximum | Anchor plane throughout | Panel 18 at 179.999641181° |

The leading A and T2 patterns retain worst deployed coverage of 50.04258% and 53.10007% respectively. Their first sampled fixed-box height exceedances bracket the largest tested passing allowance as follows.

| Leading perimeter control | Passing local error | Failing local error | Engine input at passing stop |
|---|---:|---:|---:|
| A saved | 10.12770° | 10.12780° | 178.178299716° |
| T2 fallback | 45.84640° | 45.84645° | 179.994205196° |

## Why the box changes

At the saved T2 design's original 179.99° sample, vertex 4 on panels 3 and 4 is 5.29646 cm below the anchor plane. Panel normals show **72.28571°** remaining at hinges 21–22, 22–23, 23–24, 24–25, 25–26, and 26–27. These are the only hinges with at least 10° remaining at that state. Their factors alternate in sign and share magnitude 0.000119484373. Refinement places the saved design's lowest Z between the original samples, at 179.98632° and −5.55884 cm. Its upper Z still comes from panel 18 at 177°, so the refined original-input box grows to 10.74761 cm high.

Limiting the slow row's remaining rotation to 3° excludes those states for T2. Its leading box reaches both Z bounds at the earliest permitted stop, while its X maximum is set at exact 180°. The comparison retains the original anchor and engine deployment input.

## Rebuild and control definition

The input is the full-precision stowage archive from commit `fa54baee437c216fec37cd896f30a0fa9362dcfc`. The runner checks its contents against Git and replays the four designs. It reproduces their endpoint footprints and fixed boxes from the original 301 engine-input stops before refining the local-angle grids. The original input crease is 7–8 in the 4×6 mesh. Geometry stays in the existing last-panel frame and each design retains the original 50% deployed coverage, 40 × 30 cm minimum spans, and sheet cap checks. [Fixed stowage study](RFFQM-Stowage-Study.md)

| Design | Rebuilt footprint at 180° (cm²) | Rebuilt original 0.01°-grid box X × Y × Z (cm) |
|---|---:|---:|
| A saved | 75.717462 | 13.6993 × 5.9563 × 6.5333 |
| A redesigned | 94.725095 | 15.7677 × 6.0392 × 3.9807 |
| T2 saved | 69.566266 | 12.5407 × 11.2539 × 10.4852 |
| T2 fallback | 69.565752 | 12.5407 × 11.2539 × 10.4839 |

The signed half-angle factors come from the independent mixed-mode panel tree in `rffqm_precision.py`. For unsigned local shortfall `r`, the original-input shortfall is `2 atan(abs(k) tan(r/2))`. A smaller `abs(k)` means a hinge is slower to close at a common engine activation. The same 0°–3° allowance is used for the input, the slowest perimeter-ended group, and the slowest group anywhere. The relative factor tie tolerance is `1e-10`. Each row lists all tied hinges eligible for its control choice. Panel-normal measurements verify the mapped local residual, and bracketed inversions independently recover the engine activation at 0.5°, 1.5°, and 3°. [Earlier crease-control study](Crease-Control-Study.md)

## Sampling and verification

The comparison grid starts at exact 180° and samples local shortfall in 0.01° increments. Two passes subdivide the neighborhoods of active box extrema. The T2 samples also check engine shortfalls of 0.00025° to 0.03° at 0.00025° spacing whenever they fall within the local allowance. Each box is the coordinate-wise union over the sample set. These bounds accumulate with allowed error, even when the height at a single stop falls.

The height bracket extends the local sweep in increments of 0.1° through 12° and 0.5° afterward, then subdivides where the cumulative height first exceeds 4 cm. The reported passing and failing stops are no more than 0.0001° apart. The result describes the sampled box. It also records the panel, vertex, input activation and local shortfall for each box face. The independent precision path checks recorded extrema, and escalates any geometry or signed rotation that float64 fails to resolve.

Each design is rebuilt with the 401-state deployment and established 19-state geometry and 361- and 522-state collision checks. The precision verifier screens every additional sampled stop for each comparison that fits the height cap, with full endpoint stacking reserved for exact 180°. After selecting the smallest verified perimeter-accessible box per mode, the run also screens the sampled stops from 3° to the passing side of its height bracket.

The largest panel-normal mapping error was 4.26 × 10⁻¹⁰° and the measured roots returned the mapped float64 activations. A passed 327 new stopping states in the 3° comparison and 87 additional states through its passing bracket stop. T2 passed 319 and 182 respectively. Independent 55- and 85-digit checks resolved the inconclusive float64 pair flags for T2. All 19 focused tests and all 201 tests in the full suite passed.

These results apply to ideal hinge-angle control and sampled zero-thickness folding states. A perimeter endpoint establishes a geometric candidate for mounting. Physical mounting, torque and actual clearances are outside this comparison.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_stop_control --workers 4 --output-dir outputs/rffqm_stop_control
conda run -n origami python -m pytest -q tests/studies/stowage/test_rffqm_stop_control.py tests/studies/stowage/test_crease_control_study.py tests/studies/stowage/test_rffqm_stowage_study.py tests/studies/rffqm_modes/test_rffqm_precision_followup.py
conda run -n origami python -m pytest -q
```

[Comparison CSV](../outputs/rffqm_stop_control/comparison.csv) · [Height plot](../outputs/rffqm_stop_control/height_vs_local_tolerance.png) · [Full-precision verification](../outputs/rffqm_stop_control/verification.json.gz) · [Saved command](../outputs/rffqm_stop_control/reproduce.txt)
