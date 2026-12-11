"""Render three annotated, engine-built flat patterns for the design variables.

These are illustrative geometries, not optimized or benchmark-feasible designs.
Run with ``python -m folding_demo.visualization.design_variables --output-dir NEW``.
"""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import Arc
from matplotlib.text import Text
import numpy as np

from folding_demo.adapter import MiuraDemo, UPSTREAM_COMMIT
from folding_demo.checks import CHECK_ANGLES, validate_demo
from folding_demo.geometry import (
    TOLERANCE, flat_polygon_areas, material_area,
    panel_corner_angles, projected_dimensions,
)
from folding_demo.output_paths import REPOSITORY_ROOT


INK = "#20313c"
MUTED = "#5b6b75"
BLUE = "#1678a0"
ORANGE = "#bd651c"
PURPLE = "#8050a5"
PINK = "#bd3c74"
PAPER = "#edf3f5"
BASE = dict(a=0.8, b=1.2, alpha=np.pi / 3)
GENERAL = dict(
    **BASE,
    left_lengths=[0.76, 0.84, 0.80, 0.88],
    bottom_lengths=[1.12, 1.26, 1.18, 1.32],
    bottom_offsets=np.deg2rad([[0.5, -0.3], [3.0, 2.0], [-0.5, 0.8]]),
    left_offsets=np.deg2rad([[0.3, -0.2], [-0.4, 0.3], [0.2, 0.4]]),
)
NAMES = ("figure_1_uniform", "figure_2_one_angle", "figure_3_boundary_controls")


def text(ax, x, y, label, *, size=13, color=INK, **kwargs):
    return ax.text(x, y, label, fontsize=size, color=color, **kwargs)


def canvas(title, subtitle, *, paper=False):
    fig = plt.figure(figsize=(6.5, 5.2) if paper else (14, 8.8), facecolor="white")
    if not paper:
        fig.text(0.045, 0.94, title, fontsize=23, weight="bold", color=INK)
        fig.text(0.045, 0.902, subtitle, fontsize=12.5, color=MUTED)
    return fig


def edges(faces):
    counts = Counter(tuple(sorted((int(i), int(j))))
                     for f in faces for i, j in zip(f, np.roll(f, -1)))
    return ([e for e, n in counts.items() if n == 1],
            [e for e, n in counts.items() if n == 2])


def sheet(ax, model, *, selected=()):
    xy = model.flat_vertices[:, :2]
    boundary, creases = edges(model.faces)
    colors = ["#fcebdc" if i in selected else PAPER for i in range(len(model.faces))]
    ax.add_collection(PolyCollection(xy[model.faces], facecolors=colors,
                                    edgecolors="none", zorder=1))
    for es, width in ((creases, 1.0), (boundary, 1.8)):
        ax.add_collection(LineCollection(
            xy[np.asarray(es)], colors=INK, linewidths=width, zorder=4,
        ))
    ax.set_aspect("equal")
    ax.set_axis_off()
    return xy


def frame(ax, points, margin=(0.65, 0.65)):
    lo, hi = points.min(axis=0), points.max(axis=0)
    ax.set(xlim=(lo[0] - margin[0], hi[0] + margin[0]),
           ylim=(lo[1] - margin[1], hi[1] + margin[1]))


def dimension(ax, p, q, label, color, *, offset=0.16, fontsize=15, toward=None):
    p, q = np.asarray(p), np.asarray(q)
    d = q - p
    normal = np.array([-d[1], d[0]]) / np.linalg.norm(d)
    if toward is not None and np.dot(normal, np.asarray(toward) - (p + q) / 2) > 0:
        normal *= -1
    p1, q1 = p + offset * normal, q + offset * normal
    ax.plot(*np.stack((p, p1)).T, color=color, lw=0.7, alpha=0.6)
    ax.plot(*np.stack((q, q1)).T, color=color, lw=0.7, alpha=0.6)
    ax.annotate("", xy=p1, xytext=q1,
                arrowprops=dict(arrowstyle="|-|", color=color, lw=1.15))
    ax.plot(*np.stack((p, q)).T, color=color, lw=3.0, zorder=5)
    mid = (p1 + q1) / 2 + normal * 0.11
    text(ax, *mid, label, color=color, size=fontsize, ha="center", va="center",
         bbox=dict(facecolor="white", edgecolor="none", pad=1.2), zorder=7)


def angle(ax, center, ray1, ray2, label, color, *, radius=0.28,
          label_radius=None, size=17, label_angle=None):
    center = np.asarray(center)
    start = np.degrees(np.arctan2(*np.asarray(ray1)[::-1])) % 360
    end = np.degrees(np.arctan2(*np.asarray(ray2)[::-1])) % 360
    sweep = (end - start) % 360
    if sweep > 180:
        start, sweep = end, 360 - sweep
    ax.add_patch(Arc(center, 2 * radius, 2 * radius, theta1=start,
                     theta2=start + sweep, color=color, lw=1.8, zorder=7))
    direction = np.deg2rad(start + sweep / 2 if label_angle is None else label_angle)
    label_radius = label_radius or radius * 1.65
    position = center + label_radius * np.array([np.cos(direction), np.sin(direction)])
    text(ax, *position, label, size=size, color=color, ha="center", va="center", zorder=8)
    return float(sweep)


def footer(fig, line1, line2=None):
    fig.text(0.045, 0.100, line1, fontsize=12.5, color=INK)
    if line2:
        fig.text(0.045, 0.063, line2, fontsize=11.2, color=MUTED)


def uniform_figure(model, *, paper=False):
    fig = canvas("1  Uniform Miura: repeat one panel geometry",
                 "Two edge lengths and one acute sector angle define the repeated parallelograms.", paper=paper)
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96] if paper else [0.07, 0.18, 0.86, 0.65])
    xy = sheet(ax, model, selected=(0,))
    frame(ax, xy, (0.55, 0.55) if paper else (1.15, 0.55))
    inside = xy[model.faces[0]].mean(axis=0)
    dimension(ax, xy[0], xy[5], "$a$", BLUE, offset=0.23, toward=inside, fontsize=22)
    dimension(ax, xy[0], xy[1], "$b$", ORANGE, offset=0.26, toward=inside, fontsize=22)
    measured = angle(ax, xy[0], xy[1] - xy[0], xy[5] - xy[0], r"$\alpha$", PURPLE,
                     radius=0.24, label_radius=0.43, size=23)
    np.testing.assert_allclose(np.deg2rad(measured), model.alpha, atol=1e-12, rtol=0)
    if not paper:
        text(ax, 0.5, 1.02, r"$R=4$ panel rows  ×  $C=4$ panel columns", size=14,
             ha="center", transform=ax.transAxes)
        ax.annotate(r"Same $a$, $b$ and $\alpha$" + "\nin every panel", xy=xy[model.faces[6]].mean(axis=0),
                    xytext=xy[model.faces[6]].mean(axis=0) + [2.4, 0.10],
                    fontsize=14, color=INK, ha="left", va="center",
                    arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.1))
        footer(fig, r"Illustration: $a=0.8$ (8 cm), $b=1.2$ (12 cm), $\alpha=60^\circ$.  Mesh size $R\times C$ is chosen separately.",
               r"Flat state $\gamma=0$.  Solid interior lines are creases; the outer outline is the sheet boundary.")
    return fig


def one_angle_figure(model, *, paper=False):
    fig = canvas("2  Nonuniform Miura: one angle adjustment",
                 r"Keep $a$, $b$ and $\alpha$ fixed; add the same scalar $\delta$ to two sectors at one bottom vertex.", paper=paper)
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96] if paper else [0.04, 0.18, 0.92, 0.65])
    xy = sheet(ax, model, selected=(1, 2, 5, 6, 9, 10, 13, 14))
    ax.set(xlim=(xy[:, 0].min() - 0.9, xy[:, 0].max() + 2.4),
           ylim=(xy[:, 1].min() - 0.55, xy[:, 1].max() + 0.4))
    inside = xy[model.faces[0]].mean(axis=0)
    dimension(ax, xy[0], xy[5], "$a$", BLUE, offset=0.23, toward=inside, fontsize=21)
    dimension(ax, xy[0], xy[1], "$b$", ORANGE, offset=0.25, toward=inside, fontsize=21)
    angle(ax, xy[0], xy[1] - xy[0], xy[5] - xy[0], r"$\alpha$", PURPLE,
          radius=0.23, label_radius=0.42, size=21)
    vertex = xy[2]
    for neighbor in (1, 7, 3):
        ax.plot(*np.stack((vertex, xy[neighbor])).T, color=PINK, lw=2.3, zorder=6)
    ax.scatter(*vertex, color=PINK, s=65, zorder=8)
    angle(ax, vertex, xy[3] - vertex, xy[7] - vertex, r"$\alpha^B_2$", PINK,
          radius=0.22, label_radius=0.46, size=18)
    angle(ax, vertex, xy[7] - vertex, xy[1] - vertex, r"$\beta^B_2$", PURPLE,
          radius=0.22, label_radius=0.46, size=18)
    label = (r"$\delta=+5^\circ$" + "\n" + r"$\alpha^B_2=\beta^B_2=\alpha+\delta$" if paper else
             r"$\delta=+5^\circ$" + "\nOne edited vertex: (0, 2)\n"
             + r"$\alpha^B_2=\beta^B_2=\alpha+\delta=65^\circ$")
    ax.annotate(label,
                xy=vertex, xytext=vertex + ([1.45, -0.35] if paper else [1.6, -0.15]),
                color=PINK, fontsize=16 if paper else 14,
                va="center", linespacing=1.7,
                arrowprops=dict(arrowstyle="->", color=PINK, lw=1.2))
    if not paper:
        footer(fig, "The edited angles propagate through the mesh: panel shapes and interior lengths can become nonuniform.",
               r"Flat state $\gamma=0$.  $a=0.8$, $b=1.2$ and base $\alpha=60^\circ$ are held fixed; both edited sectors increase by $\delta$.")
    return fig


def boundary_figure(model, *, paper=False):
    fig = canvas("3  Later controls: independent lengths and boundary angles",
                 "Specify the left and bottom boundaries; compatible marching determines the rest of the flat mesh.", paper=paper)
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96] if paper else [0.02, 0.19, 0.96, 0.65])
    xy = sheet(ax, model)
    ax.set(xlim=(xy[:, 0].min() - 2.25, xy[:, 0].max() + 2.35),
           ylim=(xy[:, 1].min() - 0.95, xy[:, 1].max() + 0.45))
    for i in range(4):
        face_center = xy[model.faces[4 * i]].mean(axis=0)
        dimension(ax, xy[5 * i], xy[5 * (i + 1)], rf"$\ell_{i}$", BLUE,
                  offset=0.16, fontsize=15, toward=face_center)
    for j in range(4):
        face_center = xy[model.faces[j]].mean(axis=0)
        dimension(ax, xy[j], xy[j + 1], rf"$c_{j}$", ORANGE,
                  offset=0.17, fontsize=15, toward=face_center)
    nodes = [5, 10, 15, 1, 2, 3]
    ax.scatter(xy[nodes, 0], xy[nodes, 1], s=45, facecolor="white",
               edgecolor=PURPLE, linewidth=2, zorder=8)
    corners = [0, 20, 4]
    ax.scatter(xy[corners, 0], xy[corners, 1], s=48, facecolor="white",
               edgecolor=MUTED, linewidth=1.4, marker="s", zorder=8)
    ax.annotate("(0, 0)", xy=xy[0], xytext=xy[0] + [-0.4, -0.62],
                ha="center", fontsize=11, color=MUTED,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    for i in range(1, 4):
        v = xy[5 * i]
        # The left physical sectors are alpha and pi-beta in engine order.
        angle(ax, v, xy[5 * (i + 1)] - v, xy[5 * i + 1] - v, "", PINK, radius=0.20)
        angle(ax, v, xy[5 * i + 1] - v, xy[5 * (i - 1)] - v, "", PURPLE, radius=0.20)
        ax.annotate(rf"$(\alpha^L_{i},\,\beta^L_{i})$", xy=v,
                    xytext=(-4.50, v[1] + 0.18), color=PURPLE, fontsize=17,
                    ha="center", va="center",
                    arrowprops=dict(arrowstyle="->", color=PURPLE, lw=0.9))
    bottom_labels = ((0.55, -4.7), (3.25, -3.65), (3.75, -2.0))
    for j, location in zip(range(1, 4), bottom_labels):
        v = xy[j]
        angle(ax, v, xy[j + 1] - v, xy[j + 5] - v, "", PINK, radius=0.20)
        angle(ax, v, xy[j + 5] - v, xy[j - 1] - v, "", PURPLE, radius=0.20)
        ax.annotate(rf"$(\alpha^B_{j},\,\beta^B_{j})$", xy=v, xytext=location,
                    color=PURPLE, fontsize=17, ha="center", va="center",
                    arrowprops=dict(arrowstyle="->", color=PURPLE, lw=0.9))
    if not paper:
        text(ax, -4.50, -0.90, "Left sector pairs", size=12.5, color=PURPLE, ha="center")
        text(ax, 3.75, -0.90, "Bottom sector pairs", size=12.5, color=PURPLE, ha="center")
        footer(fig,
               r"Sector split $s$: offsets $(\delta+s,\,\delta-s)$ at (0, 2).   Redistribution $t$: $c=b(1+t,1+t,1-t,1-t)$.",
               r"Left physical sectors: $\alpha^L_i$ and $\pi-\beta^L_i$.  Squares: additional general-boundary corner seeds.  Indices start at 0.")
    return fig


def verify(model, name):
    flat = model.fold(0.)
    np.testing.assert_allclose(flat, model.flat_vertices, atol=1e-12, rtol=0)
    if np.max(np.abs(flat[:, 2])) > TOLERANCE:
        raise ValueError("Illustration must be exactly flat to the geometry tolerance")
    expected = np.asarray([*model.left_lengths, *model.bottom_lengths])
    lengths = np.asarray([np.linalg.norm(flat[5 * (i + 1)] - flat[5 * i]) for i in range(4)]
                         + [np.linalg.norm(flat[j + 1] - flat[j]) for j in range(4)])
    np.testing.assert_allclose(lengths, expected, atol=1e-12, rtol=0)
    # Reconstruct all six annotated pairs from physical panel corners.
    corners = panel_corner_angles(flat, model.faces)
    bottom_sectors = np.array([[corners[j, 0], corners[j - 1, 1]] for j in range(1, 4)])
    left_sectors = np.array([[corners[4 * i, 0], np.pi - corners[4 * (i - 1), 3]]
                             for i in range(1, 4)])
    np.testing.assert_allclose(bottom_sectors, model.boundary_sectors[5:8], atol=1e-12, rtol=0)
    np.testing.assert_allclose(left_sectors, model.boundary_sectors[1:4], atol=1e-12, rtol=0)
    area = material_area(flat, model.faces)
    shoelace = float(flat_polygon_areas(flat, model.faces).sum())
    np.testing.assert_allclose(area, shoelace, atol=1e-12, rtol=0)
    if name == "uniform":
        np.testing.assert_allclose(area, 16 * model.a * model.b * np.sin(model.alpha), atol=1e-12, rtol=0)
    checks = validate_demo(model)
    endpoint = projected_dimensions(model.fold(np.pi))
    if endpoint["normal_extent"] > TOLERANCE:
        raise ValueError("Exact closure must be coplanar")
    return dict(
        name=name, left_lengths=list(model.left_lengths), bottom_lengths=list(model.bottom_lengths),
        boundary_sectors_radians=model.boundary_sectors.tolist(),
        measured_bottom_noncorner_sectors_radians=bottom_sectors.tolist(),
        reconstructed_left_noncorner_sectors_radians=left_sectors.tolist(),
        material_area_model_units=area, shoelace_area_model_units=shoelace,
        geometry_gamma_radians=CHECK_ANGLES.tolist(), geometry_checks=checks,
        exact_pi_normal_extent=endpoint["normal_extent"],
        engineering_benchmark_feasibility="not assessed; illustrative designs",
        collision_status="not screened; flat-pattern illustration",
    )


CAPTIONS = """Figure 1. Uniform Miura design variables. All panels repeat side lengths a and b and acute in-plane angle alpha; R and C count panel rows and columns. The illustrative 4-by-4 design uses a=0.8, b=1.2, alpha=pi/3. Lengths are normalized: one unit is 10 cm. All three variables are marked directly on one panel of the complete flat sheet.

Figure 2. One controlled nonuniform adjustment. The same base design receives delta=pi/36 (+5 degrees) in both bottom-sector entries at physical vertex (row 0, column 2), which is angles_bottom[:, 1] in the adapter. Both sector angles change from 60 to 65 degrees. No other boundary sector is directly edited. Compatible marching determines the remaining geometry. The base a, b, alpha and both edited sectors are marked on the complete flat sheet in the project last-panel frame.

Figure 3. Later independent boundary controls. Blue segments are left lengths ell_0 through ell_3; orange segments are bottom lengths c_0 through c_3, ordered outward from (0,0). Purple circles identify the six non-corner vertices where two sector offsets are independently available in the expanded angle family: three bottom pairs and three left pairs, together with the base alpha and eight lengths. The displayed example uses different values for all eight lengths and small independent offsets. At bottom vertices the two drawn physical panel corners are the engine alpha and beta sectors. At a left non-corner vertex the physical corners are alpha and pi-beta. The absolute general-boundary family removes the Miura reference and uses nine absolute input pairs, also freeing the three square-marked L-corner pairs; some of these corner sectors are auxiliary marching inputs, not physical panel corners. The earlier split s and redistribution t are special cases shown beneath the sheet.

All figures show engine-built illustrative geometries at gamma=0, rather than optimized winners. Gamma is the folding activation, while these sector angles describe the flat pattern. Later studies also choose discrete folding modes using boundary signs; the figures retain the historical Miura branch. The 4-by-6 layout is obtained by changing the column count. These illustrations introduce geometry controls, not deployment, coverage, or stopping-tolerance constraints. All three examples pass the existing 19-state rigidity and planarity checks, boundary-length reconstruction, exact-closure coplanarity, and area cross-checks. They are not presented as benchmark-feasible or collision-screened finalists.

Sources: docs/Uniform-Miura-Baseline.md; docs/Nonuniform-Miura-Milestone.md; docs/RFFQM-Design-Space.md; docs/RFFQM-Boundary-Lengths.md; docs/RFFQM-Boundary-Angles.md; docs/RFFQM-General-Boundary.md; folding_demo/adapter.py.
"""


def serializable(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, dict):
        return {k: serializable(v) for k, v in value.items()}
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--paper", action="store_true", help="Export compact figures without titles, footers, axes or insets; include vector PDFs")
    args = parser.parse_args()
    # A new directory keeps historical outputs and earlier illustrations read-only.
    args.output_dir.mkdir(parents=True, exist_ok=False)
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
                         "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.facecolor": "white"})
    uniform = MiuraDemo(**BASE)
    nonuniform = MiuraDemo(**BASE, delta=np.pi / 36)
    boundary = MiuraDemo(**GENERAL)
    models = (uniform, nonuniform, boundary)
    records = [verify(model, name) for model, name in zip(models, ("uniform", "one_angle", "boundary_controls"))]
    np.savez_compressed(args.output_dir / "illustrative_geometry.npz",
                        faces=uniform.faces,
                        **{f"{r['name']}_flat_vertices": m.flat_vertices for r, m in zip(records, models)})
    figures = (uniform_figure(uniform, paper=args.paper), one_angle_figure(nonuniform, paper=args.paper),
               boundary_figure(boundary, paper=args.paper))
    formats = ("pdf", "png", "svg") if args.paper else ("png", "svg")
    for name, fig in zip(NAMES, figures):
        if len(fig.axes) != 1:
            raise ValueError("Each illustration must have exactly one whole-sheet view")
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for artist in fig.findobj(Text):
            if not artist.get_visible() or not artist.get_text():
                continue
            bounds = artist.get_window_extent(renderer)
            if (bounds.x0 < 0 or bounds.y0 < 0 or bounds.x1 > fig.bbox.width
                    or bounds.y1 > fig.bbox.height):
                raise ValueError(f"Clipped annotation in {name}: {artist.get_text()}")
        if args.paper and (fig.texts or fig.axes[0].axison):
            raise ValueError("Paper figures must have no outer titles, footers or axes")
        for suffix in formats:
            fig.savefig(args.output_dir / f"{name}.{suffix}", dpi=300,
                        **dict(bbox_inches="tight", pad_inches=0.035) if args.paper else {})
        plt.close(fig)
    sources = [Path(__file__).relative_to(REPOSITORY_ROOT), Path("folding_demo/adapter.py"),
               Path("folding_demo/geometry.py"), Path("folding_demo/checks.py"),
               *[Path("docs") / p for p in ("Uniform-Miura-Baseline.md", "Nonuniform-Miura-Milestone.md",
                                           "RFFQM-Design-Space.md", "RFFQM-Boundary-Lengths.md",
                                           "RFFQM-Boundary-Angles.md", "RFFQM-General-Boundary.md")]]
    report = dict(
        command=f"conda run -n origami python -m folding_demo.visualization.design_variables {'--paper ' if args.paper else ''}--output-dir {args.output_dir}",
        git_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPOSITORY_ROOT, text=True).strip(),
        upstream_revision=UPSTREAM_COMMIT, python=platform.python_version(),
        numpy=np.__version__, matplotlib=matplotlib.__version__, clipped_annotation_count=0,
        figure_layout="one complete flat sheet per figure; annotations on the actual mesh; no insets",
        paper_presentation=args.paper,
        source_sha256={str(p): hashlib.sha256((REPOSITORY_ROOT / p).read_bytes()).hexdigest() for p in sources},
        inputs=serializable(dict(uniform=BASE, one_angle=dict(**BASE, delta=np.pi / 36), boundary_controls=GENERAL)),
        geometry_tolerance=TOLERANCE, designs=records,
        image_files=[f"{n}.{s}" for n in NAMES for s in formats],
    )
    (args.output_dir / "provenance.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    (args.output_dir / "captions.txt").write_text(CAPTIONS, encoding="utf-8")
    print(f"Wrote three annotated figures (PNG + editable SVG), geometry, captions and provenance to {args.output_dir}")


if __name__ == "__main__":
    main()
