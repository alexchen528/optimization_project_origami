# Origami optimization course project

Start with [README.md](README.md) and the [course evidence index](docs/Course-Report-Evidence.md).
Read the relevant study report before changing a formulation. Each study defines
its own design family, benchmark, guards, seeds, budgets, and verification grids.
Keep past experiments reproducible and saved inputs read-only.

## Project conventions

- Shared folding, geometry, optimization, and verification live in
  [`folding_demo/`](folding_demo/). Put experiment runners, their helpers, and
  their exporters in the matching group under [`folding_demo/studies/`](folding_demo/studies/).
  Keep study tests in [`tests/studies/`](tests/studies/) and shared tests in
  [`tests/core/`](tests/core/). Root-level forwarding modules preserve archived
  `python -m` commands.
- Use radians and normalized units. One length unit is 10 cm and one area unit
  is 100 cm². The main evaluation path uses float64. Use the existing precision
  escalation for flagged RFFQM states.
- Use the ideal rigid, zero-thickness model with cyclic face corners and
  `set_gamma(..., should_center=False)`. Gamma is the engine activation.
  In the flat last panel, take corner 0 as origin, x along 0→1, y orthogonalized
  toward corner 3, and z = x cross y. Reuse that frame throughout each design's
  path. Verify coplanarity at exact π before interpreting endpoint footprint.
  Spans and footprints are fixed-axis extents. A fixed stowage box takes six
  extrema over the whole sampled interval.
- Sum flat panel areas for material use and cross-check by polygon shoelace
  areas. Use `rows * columns * a * b * sin(alpha)` as a cross-check for uniform
  Miura. Measure panel edges and acute-equivalent corners on convex,
  nondegenerate flat panels. Use the registered projected-panel union for
  coverage when a study specifies it.
- Keep the pinned engine, license, attribution, and checksums intact. Make
  engine integrations in the [adapter](folding_demo/adapter.py). Preserve its
  marching sign conventions, stable half-angle folding arithmetic, and
  intermediate-state comparison with the pinned engine.
- Use exact parameter keys for the search cache, including finite-difference
  probes. Preserve actual evaluations and callback history. Handle expected
  geometry failures with finite solver values and let programming errors
  propagate. Keep the returned point, numerical archive, and independently
  verified winner distinct. A feasible seed alone supplies no evidence of
  convergence.
- Independently rebuild finalists, preserve signed margins and report the
  solve guard and original limits separately. The shared geometry validation
  checks all four edges, both diagonals, and planarity at tolerance `1e-10`.
  Use the study's stated deployment and collision grids. Record rejections and
  unresolved contacts separately, and describe claims at the sampled states.
- Keep full-precision inputs, source revisions and hashes, reports and
  rejection witnesses at their saved paths. Reproduce into a fresh output
  directory and run the relevant tests, including the vendored checksum test
  for any adapter work.

## Historical Miura milestones

The rules below apply to these experiments. Later layout, coverage, RFFQM mode,
and stowage studies set their own requirements.

| Study | Settings and input provenance |
|---|---|
| [Uniform baseline](docs/Uniform-Miura-Baseline.md) | 4×4 with `(a,b,alpha)=(1,1,pi/3)`, lengths in [0.5, 2], angle in [30°, 80°], 40 × 30 cm minimum spans at 90°, and cap 16 in model units. The [config](folding_demo/config.py) records SLSQP defaults and normalized feasibility tolerance. |
| [One-angle milestone](docs/Nonuniform-Miura-Milestone.md) | Initialize from the full-precision uniform solver return with delta = 0. Set `angles_bottom[:,1] += delta` on fresh boundary arrays, with delta in ±5°. Preserve delta = 0 equivalence and all 259 measured constraints. |
| [Standalone collision screen](docs/Sampled-Collision-Screen.md) | Read the saved uniform solver return and nonuniform selected candidate. Check all pairs at 361 states. Permit positive-area stacking only at exact π and write the screen results separately. |
| [Matched-budget benchmark](docs/Matched-Budget-Benchmark.md) | At cap 16, compare SLSQP's distinct evaluation count with random runs at seeds 0–19. Use the same start and independently rank and verify each trial. |
| [Material-budget sweep](docs/Material-Budget-Sweep.md) | Five caps and five paired, fixed starts. The first cap is the full-precision measured sheet area of the saved uniform solver return. |
| [Deployment-window study](docs/Deployment-Window-Study.md) | Reuse that cap and the five starts in 60 planned solves. Apply the relative `5e-6` span/material guard in the solve and check original limits on the dense deployment grid. |

## Checks

From a full Git checkout, use Python 3.12 in the [`origami` environment](environment.yml).

```sh
conda run -n origami python -m pip check
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m pytest -q
```
