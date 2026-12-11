# Design freedom, deployment requirements, and stopping tolerance

How do design freedom, deployment requirements, and stopping tolerance affect the
smallest verified folded package within the tested RFFQM families?

The saved evidence supports three answers. Extra boundary-angle freedom found
smaller 4×4 endpoint rectangles under the shared span/material benchmark.
Adding a coverage requirement changed which tested folding mode was preferred.
Interpreting a compact endpoint as a usable package required an explicit stopping
convention: the same angular allowance at different hinges permitted very
different physical configurations.

The December 11 uncached reproduction of the saved designs is the
[replayed results table](../outputs/final_numerical_review/consolidated_replay_v2/results.csv),
[verification and provenance report](../outputs/final_numerical_review/consolidated_replay_v2/verification_report.md),
[coverage benchmarks](../outputs/final_numerical_review/consolidated_replay_v2/coverage_benchmarks.csv), and
[stopping benchmarks](../outputs/final_numerical_review/consolidated_replay_v2/stopping.csv).
The [registry](../folding_demo/studies/consolidation/design_registry.json) identifies
eleven distinct saved designs and all reused roles. It references exact archive
records; it does not replace their full-precision inputs with rounded report values.
The historical [starting snapshot](Consolidation-Starting-State.json) records commit
`1e81086c060845395c797433b5d19f39b5bab590` and the pre-existing visualization changes.

## One optimization problem, several engineering requirements

For a fixed mesh and folding mode, the endpoint studies minimize the area of the
axis-aligned enclosing XY rectangle at engine activation γ = π. The design
variables determine boundary lengths and sectors. Each candidate must preserve
rigid, planar, nondegenerate panels and meet minimum deployed spans, a sheet-area
cap, and panel edge/corner bounds. SLSQP searches a guarded numerical formulation;
independent verification rebuilds finalists against the original limits. The
returned solver point, numerical archive leader, and accepted winner are distinct.

The common endpoint benchmark here requires 40 × 30 cm minimum spans throughout
85°–95°, at most 1048.379401448461 cm² of sheet, 5–20 cm panel edges, and
30°–80° acute-equivalent panel corners. A frame fixed to the flat last panel is
retained throughout each path. Material is the sum of panel areas; footprint
includes empty space inside the enclosing rectangle. Exact-π coplanarity is
checked before interpreting the endpoint area.

The geometry-freedom study has no coverage floor. The mode comparisons add a
minimum clipped projected-panel union inside a fixed 40 × 30 cm target, registered
at 90° and held fixed over the deployment interval. The stopping studies replace
the single endpoint rectangle with six coordinate extrema over a sampled interval,
and evaluate a 4 cm height limit. The height fallback minimizes height while
retaining deployment/material constraints; its verified status alone does not
mean it satisfies the 4 cm benchmark.

Family names and folding modes identify different things. Historical family A
in an earlier design-space study denotes a parameterization. Mode A in the later
coverage studies denotes the historical physical folding branch. The registry
keeps descriptive family names separate from measured folding-mode identities.

## Geometry freedom

![Replay of the shared 4×4 benchmark: footprint, material and coverage](../outputs/final_numerical_review/consolidated_replay_v2/figure_1_geometry.png)

The paired uniform and one-angle audit reproduced 115.396488528 and
97.928865784 cm² endpoint areas, a 15.13704877% reduction. Both families used
66 starts under the same benchmark. The one-angle variable is a flat boundary
sector adjustment, not an engine activation or a stopping error.

The expanded bottom-sector design G reproduced 86.060878665 cm², the historical
25.42% saving relative to uniform. Family H retained exactly that shape with six
zero left-sector offsets. The later best general-boundary design reproduced
85.565846962 cm², approximately 25.85% below uniform. It is a different design from
G, found with additional search and precision verification. The intermediate
absolute-boundary study had essentially tied G at 86.060845 cm²; the follow-up
then cleared previously inconclusive contacts and found the smaller region.
These results establish best verified designs found, with different search effort.
They do not isolate a causal improvement per added variable or prove a global optimum.

Actual material and achieved coverage accompany every footprint in Figure 1.
The later general-boundary design uses about 898.423 cm² of sheet and covers
about 38.257% of the target. The shared cap permits unequal material use, and span
feasibility alone does not establish a useful continuous deployed surface.

## Fixed-parameter mechanism and strict witnesses

The [final numerical review](Final-Numerical-Review.md) freezes the one-angle
winner's a, b and alpha and varies only delta at 128 values, with 401 deployment
states each. Its delta=0 counterfactual has the same 97.928866 cm² endpoint but
only 23.7083 cm minimum Y span, so it is infeasible. At the winning delta, Y
reaches 30.0001 cm. The endpoint area spread through that delta is only
1.49e-12 cm²; 55/85-digit representative calculations and unchanged extremum
support vertices explain the numerical plateau. Three nearby base triples show
the same local behavior. This supports an indirect gain through deployment
feasibility, not a general invariance theorem. Actual material increases along
the sweep, and the counterfactual is distinct from the optimized uniform baseline.

Nearby strict repairs remove the tiny historical signed panel-bound violations.
One angle uses delta minus 0.0001 degrees; bounded minimum-displacement SLSQP
repairs G and general in 49/82 geometry evaluations. All raw margins are
nonnegative on both original and independent paths, and complete sampled
verification passes. Strict areas are 97.928865784, 86.060877957 and
85.565903085 cm². Rounded savings remain 15.14%, 25.42% and 25.85%; historical
results above remain the saved tolerance-based designs. The
[review](Final-Numerical-Review.md) also records the precision extension to the
earlier Miura families, raw flags, real rejected controls and 226 passing tests.

## Deployment coverage

![Discrete verified mode comparisons at the tested coverage requirements](../outputs/final_numerical_review/consolidated_replay_v2/figure_2_coverage.png)

At 45% required coverage, the verified 4×4 mode A design is slightly smaller than
B2: 91.147284096 versus 91.962934141 cm². At 50%, A needs a different design with
97.700885968 cm², whereas the same B2 design remains eligible because it achieves
53.08952223%. Thus B2 leads at 50%. This is a reversal at two tested requirements,
not a continuously traced Pareto frontier. The 4×4 rerun used 8000 geometry
evaluations per mode per floor, plus the documented setup and verification work.

At 50% coverage on 4×6, the saved A and T2 endpoint winners reproduced
75.717461535 and 69.566265570 cm², an 8.12388033% T2 saving. Their achieved
coverages are about 50.0426% and 53.1002%. The final confirmation used 3600
geometry evaluations per mode. Discovery, collision repair, prior transfer
searches, compatibility setup, and verification are additional effort. The
[registry provenance](../folding_demo/studies/consolidation/design_registry.json)
and archived per-stage records preserve that distinction; equal final
confirmation does not mean equal cumulative effort.

Different crease senses redistribute the deployed projections and the folded
outline. The B2/T2 patterns can retain more registered coverage with a compact
endpoint, but their paths and closing rates differ. Coverage therefore changes
which already verified designs are eligible; the evidence does not establish
that an alternate mode is uniformly superior across requirements or layouts.

## A usable package depends on the stopping convention

![Refined stopping dimensions and added-engine-shortfall sensitivity](../outputs/final_numerical_review/consolidated_replay_v2/figure_3_stopping.png)

The four designs in Figure 3 are fixed throughout replay. A saved and T2 saved
are the endpoint winners. A redesigned was previously optimized for XY box area
over 177°–180° subject to the height cap. T2 fallback was previously optimized
for height over that interval. This consolidation performs no new optimization.

At a common engine-input shortfall of 3°, the interval is 177°–180°. A's box
redesign fits under 4 cm; the endpoint A design does not. Neither saved T2
pattern fits. The original 0.01° input grid measured the saved T2 height near
10.485 cm. Refined sampling finds a narrow lower-Z extremum around 179.98632°,
raising its fixed-box height to about 10.748 cm. The original upper-Z extremum
still belongs to a different activation. A fixed box combines both faces.
The correction changes the measured height, while preserving the rejection.
A separate, much smaller difference comes from numerical precision: the original
stowage verifier rebuilt the flat anchor at higher precision, whereas local
control usually used float64 marching. Both 55- and 85-digit replays recover the
historical original-grid bounds. The consolidation follows that original
precision policy and retains the 2–4 × 10⁻⁹ cm Y-extent differences separately;
no comparison tolerance was enlarged to hide them.

A 3° unsigned residual at selected perimeter hinges is a different requirement.
For hinge half-angle factor k and residual r, the input shortfall is
`2 atan(abs(k) tan(r/2))`. The leading A group's 3° allowance maps to about
0.538378° of engine shortfall. The T2 fallback group's allowance maps to only
0.000358819°. The latter excludes states in which a slow row is still far from
closure despite the engine input being close to 180°. The controlled hinge groups
are 4–11 or 25–32 for saved A, and 21–22 or 26–27 for T2 fallback.

Under that local convention, the leading boxes are about 75.828225 cm² ×
1.187364 cm high for A and 69.565752 cm² × 0.291692 cm high for T2, an
8.25876217% area saving with both below 4 cm. The final audit adds an illustrative
engine shortfall ε to each design's mapped local allowance, retaining the same
patterns and selected hinges. T2 reaches 4 cm near ε = 0.005436°. The XY ranking
reverses only later, near ε = 0.014659°, after T2 has failed the height cap.
There is no observed crossover while both modes fit.

These are geometric sensitivity results. Translating ε into an actuator
specification requires an explicit physical error model connecting commanded
hinge residual, input error, backlash, compliance, mounting and clearances.
A geometrically accessible perimeter endpoint alone does not establish that a
real actuator can attain this idealized motion.

## What rejected candidates and supporting studies explain

Collision rejection materially affects the accepted frontier. A smaller searched
4×6 T2 candidate crossed between panels 4 and 22 at 179.931° and was excluded.
The accepted endpoint T2 is a different repaired pattern. Independent precision
rechecks also cleared some numerical contact flags, allowing the later 4×4
historical winner to be accepted. Crossings remain rejections; unresolved
contacts are retained separately and cannot support an accepted comparison.

The [material-budget sweep](Material-Budget-Sweep.md) supports the role of
constraints: at nominal 90° with a ±5° one-angle variable, its gain persisted at
the tightest cap, grew as the cap loosened, and nearly saturated by cap 11.50
model area units. Those settings differ from Figure 1's deployment window and
±15° bound. Some original signed margins were slightly negative within the
historical normalized tolerance; they remain visible in the saved evidence.

The [constraint-sensitivity study](Constraint-Sensitivity-Study.md) explains why
span requirements cannot be treated as interchangeable. At its separate
44.25 × 30 cm, 38%-coverage material-minimization design, verified 1 mm relaxations
saved about 1.65245 cm² of sheet for length and 0.05482 cm² for width. Its local
shadow prices and finite-change checks support an active-constraint explanation;
they are not derivatives of the different Figure 1 or mode winners.

## Reproduce and scope

From a full Git checkout in the pinned Python 3.12 `origami` environment:

```sh
conda run --no-capture-output -n origami python -m folding_demo.studies.consolidation.replay --workers 4 --output-dir "$(mktemp -d)/replay"
conda run -n origami python -m pip check
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m pytest -q
```

The output directory must not already exist. The command reconstructs designs,
repeats the 401 deployment, 19 geometry, 361 standard and 522 near-closure grids,
then invokes established refined stopping and precision routines. It records
all actual sampled activations, tolerances, signed margins, original and guarded
requirements, source and implementation hashes. It independently screens the
additional stopping states without reusing historical verification caches.
Every final CSV and figure is generated from the serialized `replay.json.gz`.
Historical commands and archives remain unchanged.

The evidence concerns sampled ideal rigid, zero-thickness motion in bounded,
nonconvex design families. It does not establish continuous collision freedom,
global optimality, robustness to finite thickness, or realizable actuator
performance. Remaining research includes certified interval extrema/contact
checks, a physical thickness/control model, broader mode/layout exploration,
and controlled cumulative search budgets. The final replay and required checks passed: **213 tests**, `pip check`, and
`folding_demo.checks`, with zero unresolved measurement discrepancies. The
[validation record](Consolidation-Validation.json) also confirms source/artifact
hashes and unchanged historical/user files. The evidence supports closing the
coding phase for this sampled model. These research extensions do not block
validation of the stated results.
