# Final stopping-tolerance audit

**T2 retained the smaller perimeter-controlled box at 3° local tolerance.** It saved **6.262473 cm² (8.26%)** at ε = 0 and remained smaller at every sampled ε where both modes fit the 4 cm height limit. T2 reached the height limit at about **0.005436°** of extra engine-input shortfall. The XY ranking reversed later, at about **0.014659°**, when T2 was already **5.5850 cm** high.

![Fixed-box height and XY area versus added engine-input shortfall](../outputs/rffqm_stop_sensitivity/box_vs_extra_shortfall.png)

The two T2 curves coincide at plot scale.

## Sensitivity at fixed local tolerance

The table compares the two smallest boxes at ε = 0, keeping each design and its perimeter hinge group fixed. A redesigned and saved T2 are also included in the CSV and plot. A saved remained the smallest A box across the seven requested settings. The T2 fallback remained the smaller T2 box.

| Extra shortfall ε | A height (cm) | T2 height (cm) | A XY (cm²) | T2 XY (cm²) | Under 4 cm |
|---:|---:|---:|---:|---:|---|
| 0° | 1.1874 | 0.2917 | 75.82822 | 69.56575 | Both |
| 0.001° | 1.1896 | 1.0946 | 75.82864 | 69.56575 | Both |
| 0.003° | 1.1940 | 2.5777 | 75.82946 | 69.56576 | Both |
| 0.005° | 1.1984 | 3.7820 | 75.83029 | 69.56576 | Both |
| 0.006° | 1.2006 | 4.2577 | 75.83071 | 69.56576 | A |
| 0.01° | 1.2094 | 5.3673 | 75.83238 | 69.56578 | A |
| 0.1° | 1.4077 | 5.7338 | 75.87319 | 136.03316 | A |

| Design | Passing ε at 4 cm | Failing ε at 4 cm | Engine activation at passing stop |
|---|---:|---:|---:|
| A saved | 1.283333584945° | 1.283333655563° | 178.178288629° |
| A redesigned | 2.236399041014° | 2.236399092162° | 176.985269142° |
| T2 saved | 0.005431680261° | 0.005431681142° | 179.994209785° |
| T2 fallback | 0.005435985566° | 0.005435986447° | 179.994205196° |

Each mode retains a witness through its later passing bracket, A via the redesigned pattern and T2 via the height fallback pattern. The smallest A design exceeds 4 cm beyond the requested ε range. The first sampled XY crossover brackets ε between **0.014658996582° and 0.014659057617°**. No crossover was observed while both modes fit. At the crossover T2's lower Y face is set by panel 0 at about 179.984982°. At its 4 cm bracket that face was set by panels 12 and 18. The Y extension is the main contributor to the increase in T2 footprint.

## Limiting box faces at the height brackets

Panel IDs are zero-based. The two tables above use the same fixed last-panel frame. Each face below lists its owner and activation at the passing endpoint for the two leading designs. The CSV records the vertex IDs, exact activations, signed coordinates, and precision cross-checks for all four designs and both sides of each bracket.

| Box face | A saved at its passing endpoint | T2 fallback at its passing endpoint |
|---|---|---|
| X minimum | Panels 18, 19 at 178.178288629° | Panels 18, 19 at 179.994205196° |
| X maximum | Panels 3, 4 at 180° | Panels 3, 4 at 180° |
| Y minimum | Panels 0, 6 at 178.178288629° | Panels 12, 18 at 179.994205196° |
| Y maximum | Panels 21, 22 at 180° | Anchor panel 23 throughout |
| Z minimum | Panel 0 at 178.178288629° | Panels 3, 4 at 179.994205196° |
| Z maximum | Anchor plane throughout | Panel 18 at 179.994205196° |

## Benchmark and replay

This audit reuses the four fixed 4×6 designs from the pinned local-control and stowage archives. It retains the last-panel frame, 50% worst sampled coverage of the fixed 40 × 30 cm target, the 40 × 30 cm minimum deployed spans over 85°–95°, the **1048.379401448461 cm²** material cap, and the existing panel limits. The comparison uses one fixed box over all included stops, with a 4 cm height allowance. [Local stop study](RFFQM-Local-Stop-Control.md) · [Fixed stowage study](RFFQM-Stowage-Study.md)

| Leading design at ε = 0 | Perimeter hinges | Rebuilt XY (cm²) | Rebuilt height (cm) | Rebuilt 4 cm bracket in local hinge angle |
|---|---|---:|---:|---:|
| A saved | 4–11 or 25–32 | 75.828225 | 1.187364 | 10.12770°–10.12780° |
| T2 fallback | 21–22 or 26–27 | 69.565752 | 0.291692 | 45.84640°–45.84645° |

Their verified coverages remain 50.042582% and 53.100067%. The mapped engine shortfalls for a 3° local allowance are 0.538377786° and 0.000358819°, respectively. The input data and selected hinges are recorded with their source revisions and hashes.

## Sampling and verification

For each pattern, the earliest engine activation is 180° minus the sum of its mapped 3° shortfall and ε. The sweep starts from exact closure and keeps the same stops as ε grows. It includes the original local samples, a shared 0.00025° ε grid through 0.1°, two refinement passes around active box faces, and subdivisions of the height and footprint transitions. The prior local-angle bracket samples extend the A height checks beyond 0.1°. The threshold refinements stop at a bracket width of at most 0.0000001° in ε. The comparison uses the smallest boxes among the two applicable designs in each mode and applies the height limit when testing for a jointly feasible crossover.

All four rebuilds repeated the 401 deployment, 19 geometry, 361 standard collision and 522 near-closure collision checks. The runner reused matching sampled collision states from the pinned local-control archive and passed **3,978 additional states**, including both endpoints of the height and footprint brackets. Independent precision folds reproduced the limiting vertex coordinates and confirmed the observed signs at both bracket endpoints. These are sampled brackets in an illustrative extra-shortfall parameter.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.rffqm_stop_sensitivity --workers 4 --output-dir outputs/rffqm_stop_sensitivity
conda run -n origami python -m pytest -q tests/studies/stowage/test_rffqm_stop_sensitivity.py tests/studies/stowage/test_rffqm_stop_control.py tests/studies/stowage/test_rffqm_stowage_study.py tests/studies/rffqm_modes/test_rffqm_precision_followup.py
conda run -n origami python -m pytest -q
```

[Results CSV with all six box faces](../outputs/rffqm_stop_sensitivity/results.csv) · [Height and footprint plot](../outputs/rffqm_stop_sensitivity/box_vs_extra_shortfall.png) · [Full-precision evidence](../outputs/rffqm_stop_sensitivity/verification.json.gz) · [Saved command](../outputs/rffqm_stop_sensitivity/reproduce.txt) · [Course report evidence index](Course-Report-Evidence.md)

All 19 focused tests and all 205 tests in the full suite passed.

## Course-report conclusion

The 15.14% one-angle baseline saving, the reversal between 45% and 50% in 4×4, and the matched 4×6 T2 endpoint saving remain supported by their separate benchmarks. The stopping audit reproduces the smaller T2 box under ideal local hinge control. T2 loses the sampled height allowance before its footprint advantage reverses. The stopping conclusions apply to the sampled ideal zero-thickness geometry and the stated control convention. [Claim-by-claim evidence index](Course-Report-Evidence.md)
