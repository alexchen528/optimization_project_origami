# Final numerical review and one-angle ablation

All designs were rebuilt from full-precision archived inputs. No historical
verification cache was used. Historical archives remain unchanged.

## Fixed-parameter mechanism

Only delta changes; a, b and alpha are frozen at the archived one-angle winner.
The 115 sampled values from zero through the archived delta
give a folded-area spread of 1.49213975e-12 cm².
The corresponding 55/85-digit endpoint spreads are
{'55': '6.003280110558642564573470580516023751245071117423449224e-53', '85': '3.912143767995701977785603651838483616142368481738313348661669872598725420477059223687e-83'}. These describe the tested family and
sampled interval, not a general mathematical invariance.

At delta=0 the counterfactual uses 97.928865784 cm² and deploys
to minimum spans 44.432588314 × 23.708284122 cm.
It fails the 30 cm Y-span constraint. At the archived delta, the same frozen
triple deploys to 42.280992163 × 30.000132143 cm.
The fixed-triple delta=0 counterfactual is distinct from the independently
optimized uniform baseline, which chooses a different a, b and alpha.

The measured folded extents agree with b+4 a cos(alpha) and a sin(alpha) within
5.684e-14 and 9.237e-14 cm.
The same outer support vertices persist across these sampled patterns; changing
delta moves interior panels and the deployed geometry without moving these
endpoint supports. Three nearby base triples are reported separately.

## Strict original constraints and collision verification

| Design | Endpoint cm² | Minimum edge cm | Maximum acute angle ° | Strict accepted |
|---|---:|---:|---:|---|
| miura_4x4_uniform_window | 115.396488528 | 5.000000000020 | 47.0412867713 | True |
| miura_4x4_one_angle_window | 97.928865784 | 5.000000704109 | 80.0000572957 | False |
| miura_4x4_one_angle_window_strict_repair | 97.928865784 | 5.000002242851 | 79.9999572957 | True |
| rffqm_4x4_bottom_offsets_g | 86.060878665 | 4.999999724464 | 80.0000035870 | False |
| rffqm_4x4_bottom_offsets_g_strict_repair | 86.060877957 | 5.000000095384 | 79.9999987000 | True |
| rffqm_4x4_general_best | 85.565846962 | 4.999995103181 | 79.9997116837 | False |
| rffqm_4x4_general_best_strict_repair | 85.565903085 | 5.000000095283 | 79.9997091965 | True |

The external review's six ambiguous events were not assumed to reproduce. At
the three cited states this run found 0 raw
float64 flagged events. Full raw screens and both-precision contact probes,
including nearby activations, are preserved in review.json.gz.

Strict acceptance requires raw signed physical and bound margins >=0 on the
original path and independent path, all 401 deployment states, the 19-state
geometry protocol and both 361/522-state collision screens. The existing
historical normalized 1e-6 acceptance remains separately reported.
Confirmed crossings and unexpected contacts cannot be cleared by escalation.
Numerical ambiguity requires agreement at 55 and 85 digits and the existing
in-range ±0.05° probes. Exact-180° stacking remains allowed only at that endpoint.

## Reproduce

```sh
conda run --no-capture-output -n origami python -m folding_demo.studies.miura.final_numerical_review --workers 4 --output-dir NEW_DIRECTORY
```

delta_sweep.csv uses full-precision float serialization and physical units.
review.json.gz retains exact inputs, all measurements, raw signed constraints,
actual repair evaluations, callback history and verification witnesses.
No continuous collision, finite-thickness, or global-optimality claim is made.
