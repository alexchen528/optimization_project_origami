# Panel layout and deployed width at the tight material cap

The sweep compares layouts with 4×4, 4×6, 6×4, and 6×6 panels, where rows follow
boundary length `a` and columns follow `b`. Each layout is tested at width
thresholds of 40, 42.5, 45, and 50 cm, with a length threshold of 30 cm and a
material cap of 1048.379401448461 cm². Cases use either activation at exactly
90° or sampled activation from 85° to 95°. Both the uniform family and the
single-adjustment family with crease-design delta in [−15°, +15°] use the same
panel limits and objective. The projected rectangle is measured at exactly
180° in the fixed flat frame of the last panel.

## Search and verification

- Four reproducible scrambled Sobol seeds, 20261127 through 20261130, correspond
  to the layouts in the order above. Each family uses a sequence in log(a/b),
  alpha, and, for nonuniform designs, delta. The ratio is in [0.25, 4], as implied
  by the existing [0.5, 2] normalized bounds on `a` and `b`.
- Reference lengths are `(sqrt(r), 1/sqrt(r))` for ratio `r`. Both deployed spans,
  panel edges, sheet area, and exact folded footprint are measured once per
  reference shape. The five shared activation samples also include 90°.
  Compute the smallest scale meeting the lower span, edge, and length-variable
  requirements, and the largest scale allowed by the area, edge, and upper
  length-variable limits. Acute-equivalent panel corners are scale invariant.
- Select up to eight starts. Reserve one slot for the highest-ranked sample
  in each nonempty log-ratio quartile, then fill the rest by global rank.
  Within either ranking, sort feasible starts by folded area and near-feasible
  starts by their worst normalized violation. This preserves starts in
  narrow aspect-ratio regions even when another region has abundant feasible
  samples. A near-feasible start uses a common scale clipped to the `a,b` box.
  Use the original SLSQP settings and the 5×10⁻⁶ relative guard on the spans and
  cap. Exact duplicate starts reuse their solve within the same case.
- For each prefix, rank numerical candidates from the sampled shapes and the
  SLSQP archives by folded area. Independently rebuild and verify the original
  thresholds on one or 401 activation samples, including nonnegative original
  material and span margins. Finalists pass the 19-state geometry checks and
  the complete 361-state collision screen. The screen checks 120, 276, 276,
  and 630 unordered pairs per state for the four respective layouts.
- Rebuild each verified uniform winner with delta=0 under the corresponding
  nonuniform settings. Record this check even when a smaller nonuniform
  candidate passes first. Identical parameter vectors can reuse a check within
  the same case across nested budgets.
- Compare 512 and 1024 points with up to eight starts per budget. Extend both
  families in a comparison to 2048 when either side changes by more than 0.5%,
  remains missing at 1024, or first yields a verified design at 1024. Shared
  reference geometry is measured through 2048 up front. The summary selects
  the smallest verified footprint across the tried budgets and records the
  winning budget. Activity uses absolute guarded normalized margins ≤ 10⁻⁶.

## Observed results

The study ran 64 cases with 873 distinct SLSQP starts across the tested
prefixes. It produced verified designs in 40 cases, giving 20 paired
comparisons. The nonuniform family reduced the footprint in 19 of those
comparisons and tied the uniform family in one.

The 4×4 nominal nonuniform design first reaches an active width constraint at
42.5 cm, while the uniform design first reaches it at 50 cm. The nonuniform
design still saves 13.2% at 45 cm nominal and 3.9% at 50 cm nominal. The
30 cm length, 5 cm minimum edge, and 80° corner limits are active for the
nonuniform nominal winners through 45 cm. Across the
85°–95° activation samples, the nonuniform width constraint first becomes
active at 42.5 cm. Moving from 40 to 42.5 cm takes the nonuniform design from
97.93 to 113.62 cm² of folded footprint and reduces the savings from 15.14%
to 1.54%. At 45 and 50 cm across the window, both families reach the guarded
width, length, and material limits, with savings of 3.61% and 1.86%.

The orientation of the 24-panel mesh matters. At 45 cm nominal, the best 4×6
nonuniform footprint is 80.85 cm², compared with 266.05 cm² for 6×4. Both 6×4
families have verified designs at every width and activation requirement.
Their width, length, and material constraints are active from the 40 cm
target onward. The nonuniform savings fall from 9.71% at 40 cm to 2.23% at
50 cm nominal and from 3.23% to 0.93% in the wider activation window. For 4×6,
the search found verified designs through 45 cm nominal and at 40 cm across
the wider window. The wider-window 40 cm winner has delta=0. The search found
no verified design at any 6×6 case.

Doubling the Sobol budget from 512 to 1024 kept the same 40 cases verified.
Among them, the largest absolute footprint change was 0.000321%, below the
0.5% trigger. The remaining 24 cases went to 2048 points and still had no
search-feasible candidate. This is evidence about the tested search budgets.

The first pass ranked starts globally by feasibility and area. In the 4×4
window cases at 40 and 42.5 cm, all selected uniform starts came from the wider
`a/b` side of the range and missed a compact regime seen in the earlier
deployment-window experiment. The reported run gives both families the same
log-ratio coverage rule and recovers a 115.40 cm² uniform footprint in both cells.

## Material lower bound

Split any valid convex panel along a diagonal. Each resulting triangle has
its two panel edges adjacent to an original corner. These edges are at least
5 cm long, and the sine of their included angle is at least sin(30°) under
the acute-equivalent corner limit. Each triangle has area at least
½ × 5² × sin(30°) = 6.25 cm². A panel therefore needs at least 12.5 cm²,
and a 10×10 mesh needs at least 1250 cm², above the study cap.

The numerical results concern the tested layouts, one boundary sector-angle
adjustment, and sampled ideal zero-thickness states. The activation parameter
is an input to the folding engine. Dense sampling provides sampled coverage
and sampled collision screening, with no continuous or global optimum claim.

## Reproduction

```sh
MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output -n origami python -m folding_demo.layout_sweep --workers 8
conda run --no-capture-output -n origami python -m pytest -q
```

The checkout retains [report.json](../outputs/layout_sweep/report.json),
[summary.csv](../outputs/layout_sweep/summary.csv), and the
[footprint plot](../outputs/layout_sweep/footprint_savings.png). The
command also exports the per-start CSV from the solver records in the JSON.
Before the sweep, a fresh run of the original deployment-window experiment in
an isolated temporary directory reproduced its 12-cell summary and nominal
reference CSV byte for byte. The rectangular regression tests also reproduced
uniform coordinates and measurements with delta=0, and checked scale changes
and the perturbed model's agreement with the pinned engine. All 103 tests
passed, including the vendored engine checksum checks.
