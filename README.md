# Miura-ori folding demo

First checkpoint for the CMU optimization course project: a reproducible 4-by-4
panel Miura pattern, three folding configurations, and independent geometry
checks. The long-term objective is minimum folded footprint subject to deployed
width/length, material area, and valid folding. Optimization comes next.

## Environment and setup

Use a terminal in this repository's root on macOS. The existing conda environment
`origami` was verified with **Python 3.12.16**. NumPy 2.5.4, Matplotlib 3.11.2,
and pytest 9.2.0 are the direct runtime/check dependencies; `requirements.txt`
also pins their transitive dependencies. SciPy, SymPy, and uncertainties are not
needed for this milestone's vendored subset.

For an existing environment, verify first:

```sh
conda run -n origami python --version
conda run -n origami python -m pip check
```

If dependencies are missing or differ, install the recorded snapshot:

```sh
conda run -n origami python -m pip install -r requirements.txt
```

To create the environment on another machine (when `origami` does not exist):

```sh
conda env create -f environment.yml
```

The version pins record the tested snapshot; they are not a platform-specific
conda binary lock. Run the checks again on a different platform. No full upstream
package installation, network access at runtime, or editable install is required.
In VS Code, use **Python: Select Interpreter** and select the `origami` environment.
Commands below explicitly select it, independently of terminal activation.

## Run

```sh
conda run -n origami python -m folding_demo
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m pytest -q
```

The demo runs validation before writing:

- `outputs/miura_states.png`: flat, partially folded, and fully folded, with a
  common view scale and reference axes.
- `outputs/miura_states.npz`: vertex arrays of shape `(25, 3)`, cyclic face indices
  `(16, 4)`, activation angles, and the origin/basis used for measurements.
- `outputs/miura_report.json`: seed, engine commit, runtime versions, frame,
  dimensions, material area, and residuals for all sampled angles.

Use `--output-dir PATH` to change the output directory. Plotting uses the headless
Agg backend by default and a repository-local `.cache/matplotlib` directory, so
no macOS GUI or writable home cache is required. `MPLBACKEND` and `MPLCONFIGDIR`
can override those defaults. The numerical results are deterministic; PNG/NPZ
files need not be byte-identical across library or platform versions.

## Architecture and execution flow

The current milestone generates and validates a fixed 4-by-4 Miura fold. The
optimizer and collision screening are later project work and are not part of
this pipeline.

```mermaid
flowchart LR
    subgraph Entrypoints
        DEMO["python -m folding_demo"]
        CHECK["python -m folding_demo.checks"]
        TEST["python -m pytest"]
    end

    subgraph Demo["folding_demo/"]
        MAIN["__main__.py<br/>orchestrates demo and writes artifacts"]
        ADAPTER["adapter.py<br/>builds seed and adapts fold coordinates"]
        VALIDATE["checks.py<br/>samples folding path and validates"]
        GEOMETRY["geometry.py<br/>independent rigidity, planarity,<br/>frame, and metric calculations"]
    end

    subgraph Engine["third_party/RFFQMOrigami/ (pinned, unchanged)"]
        MARCH["MarchingAlgorithm<br/>constructs 5 x 5 vertices"]
        RFFQM["RFFQM<br/>folds for activation gamma"]
    end

    OUTPUTS["outputs/<br/>miura_states.png<br/>miura_states.npz<br/>miura_report.json"]
    REGRESSION["tests/test_folding.py<br/>regressions and vendored checksums"]

    DEMO --> MAIN
    CHECK --> VALIDATE
    TEST --> REGRESSION
    MAIN --> ADAPTER
    MAIN --> VALIDATE
    ADAPTER --> MARCH --> RFFQM
    ADAPTER --> GEOMETRY
    VALIDATE --> ADAPTER
    VALIDATE --> GEOMETRY
    MAIN --> OUTPUTS
    REGRESSION --> ADAPTER
    REGRESSION --> GEOMETRY
```

```mermaid
flowchart TD
    START([Run demo]) --> INIT["Create MiuraDemo"]
    INIT --> SEED["Build fixed 4 x 4 seed<br/>unit crease lengths, angle pi/3, sigma = -1"]
    SEED --> FRAME["Set reference frame from fixed panel (3, 3)"]
    FRAME --> SWEEP["Fold and check 19 gamma values<br/>from 0 through exactly pi"]
    SWEEP --> GEOMETRY{"All panel edges, diagonals,<br/>and planarity within 1e-10?<br/>Endpoints and repeatability valid?"}
    GEOMETRY -- No --> FAIL(["Raise validation error; write no demo outputs"])
    GEOMETRY -- Yes --> STATES["Generate flat, partial (pi/2),<br/>and fully folded (pi) states"]
    STATES --> SAVE["Write figure, coordinate arrays,<br/>and JSON report"]
    SAVE --> DONE([Complete])

    NOTE["Collision freedom, layer ordering,<br/>and manufacturability are not certified"]
    DONE -. scope note .-> NOTE
```

## Mathematical conventions

The fixed seed has 16 parallelogram panels and 25 shared vertices, unit boundary
crease lengths, base sector angle `pi/3`, and the Miura `sigma=-1` branch. Angles
are in radians and lengths in arbitrary units. Upstream activation `gamma` is
used directly: 0 is the flat crease pattern, `pi/2` is the selected partial
configuration, and **exactly `pi`** is the fully flat-folded endpoint. Different
crease families generally have different dihedral angles at a given gamma.

Every fold uses `should_center=False`. The last panel (zero-based row 3, column 3)
stays fixed. Its cyclic corners are `(3,3), (3,4), (4,4), (4,3)` on the vertex grid.
The frame origin is its first corner; x follows the first edge; y is the direction
toward its fourth corner with the x component removed; z is x cross y. The frame
is constructed once from the flat seed and reused in every state. If `B` holds
those orthonormal basis vectors as columns, row-vector coordinates are
`(vertices_world - origin) @ B`. Frame metadata is saved in the report.

Width and length are bounding extents along x and y. Their product is an enclosing
projected rectangle in these declared axes, not a minimum-area rectangle over
rotations or the union area of projected panels. In the partial state it measures
projection onto the anchor plane. In the folded endpoint all vertices must lie
in that plane before interpreting it as a folded footprint. Material area is
the sum of all panel areas, counting stacked panels separately.

Independent checks compare **all four edges and both diagonals of every panel**
against the flat seed. Planarity is the fourth corner's distance from the plane
through the first three, divided by the longest diagonal. The dimensionless
tolerance is `1e-10`; degeneracy and nonfinite coordinates are rejected. Nineteen
states include 17 evenly spaced angles on `[0, pi]` plus `1e-6` and `pi-1e-6`.
Checks also cover endpoint coplanarity, positive projected footprint, a nonflat
partial state, the stationary anchor, and repeatability after intervening folds.
Regression tests verify that diagonal changes and warped panels are detected
and that the declared frame recovers the footprint after a rigid world rotation.

These checks establish numerical panel rigidity and planarity for this seed at
the sampled angles. They do **not** screen collisions, certify continuous-path
nonintersection, determine layer ordering, or model finite thickness. Exact
endpoint panel stacking is allowed in this ideal zero-thickness model. This demo
is a pipeline checkpoint, not the final optimization contribution.

## Engine and attribution

The adapter uses Alon Sardas's
[RFFQMOrigami](https://github.com/AlonSardas/RFFQMOrigami) at commit
`9a9566f0fb0f636c02ac07138a07fa027c78a133`. The numerical core and its required
utilities are vendored unchanged so a clone of this project is self-contained.
See `third_party/RFFQMOrigami/UPSTREAM.md` for provenance and the file manifest,
and its `LICENSE` for the preserved GPLv3 license. New demo code uses the same
GPL-3.0-only license; see the root `LICENSE`.

The upstream core cites Feng, Dang, James, and Plucinsky, *The designs and
deformations of rigidly and flat-foldable quadrilateral mesh origami*,
https://doi.org/10.1016/j.jmps.2020.104018. Project formulation and scope are in
`docs/`; contributor conventions and commands are in `AGENTS.md`.
