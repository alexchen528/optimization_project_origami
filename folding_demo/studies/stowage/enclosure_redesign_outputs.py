"""Save the enclosure study's comparison, search records, and height figure."""

import json
import platform

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import scipy

from folding_demo.studies.layout_coverage.layout_sweep_outputs import write_csv
from folding_demo.output_paths import REPOSITORY_ROOT, protect_inputs

COMMAND = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
           "-n origami python -m folding_demo.enclosure_redesign_study")


def start_rows(report):
    for family, rounds in report["cases"].items():
        for round_id, result in enumerate(rounds, 1):
            for run in result["runs"]:
                p = run["returned_parameters"] or {}
                yield {
                    "family": family, "round": round_id, "start_id": run["start_id"],
                    "start_source": run["start"]["source"],
                    "start_parameters_units_and_radians": " ".join(str(x) for x in run["start"]["x"]),
                    "initial_guarded_feasible": run["initial_numerically_feasible"],
                    "solver_success": run["solver"]["success"], "solver_status": run["solver"]["status"],
                    "solver_message": run["solver"]["message"],
                    "returned_a": p.get("a"), "returned_b": p.get("b"),
                    "returned_alpha_rad": p.get("alpha_radians"), "returned_delta_rad": p.get("delta_radians"),
                    "returned_guarded_feasible": run["returned_numerically_feasible"],
                    "returned_max_normalized_violation": run["returned_max_normalized_violation"],
                    "returned_footprint_cm2": run["returned_footprint_cm2"],
                    "best_guarded_footprint_cm2": run["best_guarded_footprint_cm2"],
                    "evaluation_limit": run["evaluation_limit"],
                    "new_local_evaluations": run["counts"]["new_geometry_evaluations"],
                    "reused_local_evaluations": run["counts"]["reused_geometry_evaluations"],
                    "geometry_failures_in_start": run["counts"]["geometry_failures"],
                    "budget_exhausted": run["counts"]["budget_exhausted"], "elapsed_seconds": run["elapsed_seconds"],
                }


def plot_height(report, output):
    fig, ax = plt.subplots(figsize=(8, 4.6), layout="constrained")
    ax.axhline(4, color="#596575", linestyle=":", linewidth=1.6, label="4 cm height limit")
    for family, label, color in (("uniform", "Uniform", "#23679b"), ("nonuniform", "One adjustment", "#a23f22")):
        for stage, options in (
                ("before", {"alpha": .55, "linestyle": "-", "linewidth": 3.4}),
                ("after", {"linestyle": "--", "linewidth": 2.1})):
            check = (report["controls"] if stage == "before" else report["winners"]).get(family)
            if check:
                rows = check["stowage"]["states"]
                ax.plot([r["gamma_degrees"] for r in rows], [r["height_cm"] for r in rows],
                        label=f"{label} · {stage}", color=color, **options)
    ax.set(xlim=(177, 180), ylim=(0, 5.2), xticks=np.linspace(177, 180, 7),
           xlabel="Engine activation γ (degrees)", ylabel="Total package height (cm)")
    ax.set_title("Stowage height before and after redesign", loc="left", fontweight="bold")
    ax.grid(axis="y", alpha=.25)
    ax.legend(loc="upper right", facecolor="white", edgecolor="none", framealpha=.95)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save(report, output):
    protect_inputs(output, ("verification.json", "summary.csv", "per_start.csv", "reproduce.txt",
                            "height_vs_activation.png"), tuple(REPOSITORY_ROOT / path for path in report["input_sha256"]))
    output.mkdir(parents=True, exist_ok=True)
    report["runtime"] = {"python": platform.python_version(), "numpy": np.__version__,
                         "scipy": scipy.__version__, "matplotlib": matplotlib.__version__}
    (output / "verification.json").write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    write_csv(output / "summary.csv", iter(report["results"]))
    write_csv(output / "per_start.csv", start_rows(report))
    (output / "reproduce.txt").write_text(COMMAND + "\n")
    plot_height(report, output / "height_vs_activation.png")
