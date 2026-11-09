"""Footprint versus hypothetical activation-gamma window, distinct from design delta."""

import matplotlib.pyplot as plt
import numpy as np


def save_window_plot(report, path):
    fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
    colors = ("#267087", "#cf7a30", "#5b8d45", "#865a9d")
    for setting, color in zip(report["design_settings"], colors):
        cells = sorted((c for c in report["cells"] if c["design_setting"]["id"] == setting["id"]),
                       key=lambda c: c["activation_half_width_degrees"])
        x = [c["activation_half_width_degrees"] for c in cells]
        y = [c["winner"]["folded_footprint_cm2"] if c["winner"] else np.nan for c in cells]
        label = "Uniform design: delta=0" if setting["id"] == "uniform" else f"Nonuniform design: delta bound +/-{setting['design_delta_bound_degrees']:g} degrees"
        ax.plot(x, y, "o-", color=color, linewidth=2, label=label)
        for c in cells:
            if c["winner"] is None:
                ax.text(c["activation_half_width_degrees"], 0.03, f"Missing: {setting['id']}",
                        transform=ax.get_xaxis_transform(), rotation=90, fontsize=8, color=color)
    ax.set_xticks(report["activation_half_widths_degrees"])
    ax.set_xlabel("Activation gamma window half-width (degrees around gamma=90 degrees)")
    ax.set_ylabel("Verified fully folded enclosing footprint (cm²)")
    ax.set_title("Deployment-window study | hypothetical activation errors\n"
                 f"Original sheet-area cap {report['original_material_cap_cm2']:.2f} cm²; five paired starts and a common numerical guard")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=9)
    fig.savefig(path, dpi=180)
    plt.close(fig)
