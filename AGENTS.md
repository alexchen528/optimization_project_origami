# Origami optimization course project

Read `docs/` before changing the formulation. The objective is folded enclosing
rectangle area, subject to deployed projected width/length, material area, and
valid folding. This milestone is only the 4x4 Miura folding demo and independent
geometry validation. Optimization and collision screening come later.

Conventions: ideal zero-thickness rigid quadrilateral panels; cyclic face corners;
arbitrary length units; all angles in radians. Upstream `gamma` runs from 0
(flat) to pi (fully flat-folded); it is not every crease's dihedral angle.
Always call `set_gamma(..., should_center=False)`. Use the fixed last panel
(row 3, column 3, zero based) as anchor: corner 0 is the origin, x follows 0->1,
y is the orthogonalized direction toward corner 3, z=x cross y. Projected width
and length are x/y extents in that frame. The rectangle is neither panel union
area nor a minimum-area rectangle over rotations. Material area sums panel areas.

Use Python 3.12 in conda environment `origami`. From the repository root:

```sh
conda run -n origami python -m folding_demo
conda run -n origami python -m folding_demo.checks
conda run -n origami python -m pytest -q
```

The engine snapshot in `third_party/RFFQMOrigami/` is unmodified and pinned.
Preserve its GPLv3 license, attribution, and source checksums. Put integration
logic in the adapter. Validate all four edges and both diagonals against the
flat seed, plus panel planarity, with dimensionless tolerance 1e-10. Test exact
endpoints; do not silently replace pi with a partial fold. Passing geometry
checks does not certify collision freedom, layer ordering, or manufacturability.
