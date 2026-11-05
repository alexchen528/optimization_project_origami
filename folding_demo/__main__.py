"""Save a three-state figure, coordinates, and a reproducible validation report."""

import argparse
import importlib.metadata
import json
from pathlib import Path
import platform

import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

from .adapter import MiuraDemo, UPSTREAM_COMMIT
from .checks import validate_demo
from .geometry import material_area, projected_dimensions


def save_figure(states, faces, path):
    fig = plt.figure(figsize=(14, 5.4), facecolor="white")
    fig.suptitle("Miura-ori | 4 x 4 rigid panels", fontsize=18, y=0.95)
    all_vertices = np.concatenate(list(states.values()))
    low, high = all_vertices.min(axis=0), all_vertices.max(axis=0)
    center = (low + high) / 2
    radius = 0.55 * np.max(high - low)
    colors = ["#287f8e" if i % 2 else "#75bdba" for i in range(len(faces))]
    for k, (name, vertices) in enumerate(states.items(), start=1):
        ax = fig.add_subplot(1, 3, k, projection="3d", proj_type="ortho")
        ax.add_collection3d(Poly3DCollection(
            vertices[faces], facecolors=colors, edgecolors="#173b49", linewidths=0.9
        ))
        for axis, mid in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), center):
            axis(mid - radius, mid + radius)
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=38, azim=-60)
        ax.set_xlabel("x", labelpad=0)
        ax.set_ylabel("y", labelpad=0)
        ax.set_zlabel("z", labelpad=0)
        ax.tick_params(labelsize=7, pad=0)
        dimensions = projected_dimensions(vertices)
        gamma_label = ("0", r"\pi/2", r"\pi")[k - 1]
        ax.set_title(f"{name.capitalize()} | $\\gamma={gamma_label}$", fontsize=12, pad=6)
        ax.text2D(0.5, -0.14,
                  f"Projected rectangle: {dimensions['projected_rectangle_area']:.3f}",
                  transform=ax.transAxes, ha="center", fontsize=10)
    fig.text(0.5, 0.075,
             "Same scale and fixed anchor-panel axes in all views. 1 length unit = 10 cm.",
             ha="center", fontsize=10)
    fig.text(0.5, 0.03,
             "Exact zero-thickness folded endpoint; overlapping panels do not establish a physical layer order.",
             ha="center", fontsize=9, color="#555555")
    fig.subplots_adjust(left=0.02, right=0.97, bottom=0.20, top=0.80, wspace=0.06)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    args = parser.parse_args()
    model = MiuraDemo()
    validation = validate_demo(model)
    states = {name: model.fold(gamma) for name, gamma in
              zip(("flat", "partial", "folded"), (0, np.pi / 2, np.pi))}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    save_figure(states, model.faces, args.output_dir / "miura_states.png")
    np.savez(args.output_dir / "miura_states.npz", **states, faces=model.faces,
             gamma_radians=np.array([0, np.pi / 2, np.pi]),
             frame_origin=model.origin, frame_basis=model.basis)
    report = {
        "upstream_commit": UPSTREAM_COMMIT,
        "python": platform.python_version(),
        "dependencies": {n: importlib.metadata.version(n) for n in ("numpy", "matplotlib")},
        "seed": {"panel_rows": 4, "panel_columns": 4, "crease_length": 1.0,
                 "sector_angle_radians": float(np.pi / 3), "sigma": -1},
        "frame": {"anchor_panel_row_column_zero_based": [3, 3],
                  "origin_world": model.origin.tolist(),
                  "basis_columns_world": model.basis.tolist(),
                  "rule": "origin corner 0; x along 0->1; y toward 3, orthogonalized; z=x cross y"},
        "material_area": material_area(model.flat_vertices, model.faces),
        "units": {"centimeters_per_length_unit": 10, "square_centimeters_per_area_unit": 100},
        "configurations": {name: {"gamma_radians": float(gamma),
                                  **projected_dimensions(states[name])}
                           for name, gamma in zip(states, (0, np.pi / 2, np.pi))},
        "validation": validation,
    }
    (args.output_dir / "miura_report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"PASS: {validation['panel_count']} panels at {validation['angle_count']} angles")
    for key in ("max_relative_edge_error", "max_relative_diagonal_error", "max_scaled_planarity_error"):
        print(f"  {key}: {validation[key]:.3e}")
    for name, dimensions in report["configurations"].items():
        print(f"  {name}: projected rectangle area = {dimensions['projected_rectangle_area']:.6f}")
    print(f"Saved figure, coordinates, and report to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
