# Final numerical review: strict repairs and the one-angle mechanism

This December 11, 2026 review adds independent precision support for the earlier
Miura families, nearby strictly feasible witnesses, and a fixed-parameter
ablation. It does not replace the archived searches. The current evidence is:

- [Fresh eleven-design replay](../outputs/final_numerical_review/consolidated_replay_v2/verification_report.md),
  [measurements](../outputs/final_numerical_review/consolidated_replay_v2/results.csv),
  [181 comparisons](../outputs/final_numerical_review/consolidated_replay_v2/discrepancies.csv),
  and [full verification](../outputs/final_numerical_review/consolidated_replay_v2/replay.json.gz).
- [Ablation and strict-repair report](../outputs/final_numerical_review/study_v2/report.md),
  [146 full-precision measurement rows](../outputs/final_numerical_review/study_v2/delta_sweep.csv),
  [strict comparison](../outputs/final_numerical_review/study_v2/strict_comparison.csv),
  and [inputs, evaluations and complete verification](../outputs/final_numerical_review/study_v2/review.json.gz).
- [Scalar constraint brackets](../outputs/final_numerical_review/limits/limits.json)
  and [all actual bracket evaluations](../outputs/final_numerical_review/limits/full_precision.json.gz).

The starting commit is `945f89edcfc0ae29cb85d202e6b09ba7552f19c2` with local
changes, recorded explicitly in each run. Source hashes and runtime versions are
saved with the experiments. The [starting state](../outputs/final_numerical_review/starting_state.json)
hashes historical output files and the user's existing visualization and paper
edits. Saved inputs remain read-only. The older `outputs/consolidated_replay/`
remains the historical consolidation; the new replay is authoritative for this
review's reproduction of those same saved designs. Strict witnesses have separate
parameters and are not substituted into historical tables.

## Why the extra angle helps

The main one-angle optimization jointly varies `a`, `b`, `alpha`, and `delta`.
This ablation freezes its full-precision base triple at
`(0.5282590181954889, 1.2235891310806324, 1.2002402816414433)` in model
lengths/radians and rebuilds the marched mesh at every delta. There are 128 main
points: 0 through 12.5 degrees in 0.1-degree steps, the archived delta, and the
strict-repair delta. Each has 401 deployment states. Three nearby triples add
18 measurements: increase `a` or `b` by 0.005 model units (0.05 cm), or decrease
`alpha` by 0.25 degrees, at six representative deltas.

![Fixed-parameter one-angle mechanism](../outputs/final_numerical_review/study_v2/one_angle_mechanism.png)

[Vector PDF](../outputs/final_numerical_review/study_v2/one_angle_mechanism.pdf) ·
[SVG](../outputs/final_numerical_review/study_v2/one_angle_mechanism.svg)

| Delta (degrees) | Endpoint (cm²) | Minimum deployed X (cm) | Minimum deployed Y (cm) |
|---|---:|---:|---:|
| 0 | 97.928866 | 44.432588 | 23.708284 |
| 5 | 97.928866 | 44.369354 | 26.706680 |
| 10 | 97.928866 | 42.826819 | 29.409434 |
| 11 | 97.928866 | 42.330112 | 29.891885 |
| Archived 11.231354756087569 | 97.928866 | 42.280992 | 30.000132 |
| Strict 11.23125475608757 | 97.928866 | 42.280985 | 30.000086 |

Across the 115 points through the archived delta, float64 endpoint areas range
from 97.92886578416577 to 97.92886578416726 cm²: a spread of
1.4921397450962104e-12 cm². Independent endpoint calculations at the six
representative deltas reduce the spread to 6.00e-53 and 3.91e-83 cm² at 55 and
85 digits. The plot uses a 0–125 cm² area axis rather than magnifying roundoff.

The folded X extent remains 19.88790897039336 cm and Y about 4.92404032671055 cm.
The same support vertices persist: X minima at grid vertices (4,1)/(4,3), and
maxima at (0,0)/(0,2)/(0,4). The measured extents match `b + 4*a*cos(alpha)`
and `a*sin(alpha)` within 5.69e-14 and 9.24e-14 cm. Delta moves other panel
positions and changes the deployed motion without moving these endpoint
supports. The three nearby triples show the same numerical plateau at their
sampled values, with area spreads below 8.39e-13 cm². This is local geometric
evidence, not a general invariance theorem.

The frozen delta=0 sheet fails the 30 cm Y requirement by 6.2917 cm, despite
its small footprint. Increasing delta increases its minimum deployed Y and
changes X, coverage, panel edges and corners. Actual sheet material rises from
964.000356 to 1046.312058 cm²; a common cap does not mean equal material use.
The 40 cm X condition remains slack. Scalar-margin brackets locate the Y
threshold near 11.231070610 degrees, the 80-degree corner limit near
11.231297460 degrees, the 5 cm edge limit near 11.231400515 degrees, and the
material cap near 11.527747266 degrees. Dense deployment is also saved at the
bracket endpoints. Only the separately screened repair is asserted feasible;
these brackets do not certify all intervening collision states or designs.

Thus the evidence supports an indirect mechanism: the boundary adjustment lets
the optimizer use a compact base triple that would otherwise fail deployment.
The fixed-triple delta=0 counterfactual is infeasible and is distinct from the
independently optimized, feasible uniform baseline at 115.396488528 cm².

## Strict physical feasibility

The historical normalized 1e-6 panel-bound tolerance remains unchanged. The new
strict criterion requires every raw physical and parameter-bound margin to be
nonnegative, on both the original path and the independently reconstructed path,
plus all geometry/deployment/collision checks. Uniform already satisfies it.

| Design | Historical area (cm²) | Strict witness area (cm²) | Strict min edge (cm) | Strict max acute corner (degrees) |
|---|---:|---:|---:|---:|
| One angle | 97.928865784166 | 97.928865784166 | 5.000002242851 | 79.999957295736 |
| Bottom offsets G | 86.060878664520 | 86.060877957358 | 5.000000095384 | 79.999998700000 |
| Later general | 85.565846962173 | 85.565903084922 | 5.000000095283 | 79.999709196474 |

For one angle, decreasing delta by exactly 0.0001 degrees while holding the base
triple fixed removes the 0.00005730-degree corner excess. For G and general,
bounded SLSQP minimizes normalized parameter displacement. Each coordinate is
restricted to 2e-5 of its original parameter interval, with a 2e-8 normalized
inward constraint guard and a 250-evaluation limit per design. These solves use
49 and 82 actual cached geometry evaluations, respectively, and both report
success. The numerical archive, solver return, selected point, finite-difference
probes and callback histories remain separate in the saved review.

All three repairs pass 401 deployment states, 19 geometry states, and both
361/522-state collision screens, with independent 55/85-digit motion/contact
checks. The strict G and general minimum Y spans are 30.000170313 and
30.000133056 cm. Their sheets use 1001.047937912 and 898.423287027 cm². The
repairs are nearby feasibility witnesses, not newly established optima.

The reported 15.14%, 25.42%, and 25.85% savings do not change. At six area
decimals, G changes from 86.060879 to 86.060878 cm², and general from
85.565847 to 85.565903 cm². Historical numbers remain explicitly identified.

## Collision precision and reproducibility

The existing independent flat march, hinge graph, panel-tree fold and precise
contact predicate are reused for uniform, one-angle and expanded G inputs.
Boundary arithmetic is reconstructed directly from the exact binary parameter
vector in mpmath, including pi-minus-alpha reference sectors and offsets.
Seed agreement, flat geometry, signed folding mode, rigid motion, independent
precision agreement and comparison with the pinned engine are checked. The new
Miura paths also require original/independent coordinate agreement at the
existing 1e-10 geometry tolerance.

Original float64 screens remain in the records. Only an ambiguous primary
classification may be adjudicated; confirmed crossings, unexpected contacts,
incomplete pair enumeration, disagreement between 55 and 85 digits, or an
unresolved in-range +/-0.05-degree probe cannot be accepted. Exact-pi stacking
is allowed only at that endpoint. No existing tolerance was enlarged.

This platform reproduced no inconclusive events for the archived uniform,
one-angle or G winners, including the external review's three cited activations.
All 120 pairs at each cited activation passed both independent precisions; the
two identified shared creases also passed the nearby probes. This observation
does not deny platform-dependent roundoff in the independent review. The new
strict G witness actually produces eleven raw near-closure ambiguities, all
cleared by both precisions and nearby states. The historical/strict general
designs produce 357/365 such raw events, retained and independently resolved.

Real negative controls remain crossings at both precisions: B7 panels 8/10 at
38.5 degrees and a rejected T2 layout-transfer candidate's panels 2/20 at
179.961 degrees. These supplement tests that forbid any adjudication of already
confirmed crossings or unexpected point/edge contacts. Controlled ambiguous
shared-edge regression inputs exercise the precision fallback even on machines
where the float64 screen already clears that edge.

During implementation, a new coordinate gate was initially applied too broadly
to the existing general-RFFQM precision recovery. It rejected B2 because its
independent exact-input reconstruction corrects float64 marching error: the
coordinate difference scaled by panel diagonal is 2.23e-10, while the flat
sheet-scaled difference is 6.60e-11. The gate is now restricted to the newly
supported Miura paths; the established general recovery retains its existing
independent geometry, branch and motion tests. Both coordinate diagnostics are
saved, rather than enlarging a tolerance. The first replay's failure and
[diagnostic](../outputs/final_numerical_review/b2_motion_diagnostic.json) remain
available under `consolidated_replay/`; `consolidated_replay_v2/` is the completed
run. Similarly, `study_v2/` supersedes the exploratory `study/` output.

## Reconciliation and checks

The fresh eleven-design replay makes 181 measurement comparisons with zero
unexplained discrepancies. The 45%/50% 4×4 ranking reversal remains; 4×6 T2
retains an 8.12388033% endpoint saving and an 8.25876217% perimeter-control box
saving. The refined original-input saved T2 height is still 10.747609101 cm.
The original-grid/high-precision frame distinctions, unequal cumulative search
effort and different local/input stopping requirements remain explicit in the
fresh replay report. This replay does no new optimization.

- [Full tests](../outputs/final_numerical_review/test_results_final.txt): 226 passed.
- [Dependency check](../outputs/final_numerical_review/pip_check.txt): no broken requirements.
- [Shared geometry checks](../outputs/final_numerical_review/geometry_checks.json): all 19 states passed.

The report guidance, project requirements, proposal and the user's supplied
local guidance copy were read. A separate `Prof-optimization-proposal-feedback.txt`
was unavailable; the collision/baseline/valid-mesh concerns quoted in the task
were addressed directly. The paper retains the existing style and illustrative
whole-sheet variable diagrams, adds the ablation and strict-repair evidence,
and cites the related volume-efficient modified-Miura antenna packing study.
The model remains sampled, rigid and zero thickness. No global optimum,
continuous collision freedom, finite-thickness feasibility, or measured
actuator performance is claimed.

## Reproduce into fresh directories

```sh
conda run --no-capture-output -n origami python -m folding_demo.studies.miura.final_numerical_review --workers 4 --output-dir /tmp/new-final-review
conda run --no-capture-output -n origami python -m folding_demo.studies.miura.one_angle_limits --output-dir /tmp/new-angle-limits
conda run --no-capture-output -n origami python -m folding_demo.studies.consolidation.replay --workers 4 --output-dir /tmp/new-consolidated-replay
conda run -n origami python -m pip check
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m pytest -q
```

Every output directory above must be new. Large verification archives stay in
this repository; the paper carries only compact tables, provenance summaries,
the mechanism figure and its standalone renderer.
