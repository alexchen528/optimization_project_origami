"""CSV, provenance, and verified compactness–coverage trade-off plot."""

import importlib.metadata
import json
import platform

import matplotlib.pyplot as plt

from folding_demo.adapter import UPSTREAM_COMMIT
from .layout_sweep_outputs import write_csv
from .width_material_outputs import measurement_columns

REPRODUCTION = ("MPLCONFIGDIR=.cache/matplotlib MPLBACKEND=Agg conda run --no-capture-output "
                "-n origami python -m folding_demo.compactness_coverage_study --workers 4")
LABELS = {"uniform": "Uniform", "nonuniform": "One adjustment", "two_adjustments": "Two adjustments"}


def summary_rows(report):
    previous = {(c["family"], c["cap_cm2"]): c["winner"] for c in report["cells"]}
    for cell in report["cells"]:
        w = cell["winner"]
        cap = cell["cap_cm2"]
        one = previous["nonuniform", cap]
        cov = w["worst_coverage"] if w else {}
        measurement = measurement_columns(w)
        delta = measurement.pop("delta_degrees")
        yield {"family": cell["family"], "footprint_cap_cm2": cap, "status": "verified" if w else "unresolved",
               "worst_coverage_percent": 100 * cov["value"] if w else None,
               "worst_coverage_activation_degrees": cov.get("activation_gamma_degrees"),
               "search_t_percent": 100 * w["search_t"] if w else None,
               "signed_coverage_margin_to_t_percentage_points": 100 * w["signed_margin_to_t"] if w else None,
               "coverage_gain_vs_one_adjustment_percentage_points": 100 * (cov["value"] - one["worst_coverage"]["value"])
               if w and one else None,
               "signed_footprint_cap_margin_cm2": 100 * w["folded_footprint_margin"]
               if w and w["folded_footprint_margin"] is not None else None,
               "solve_rounds": len(cell["rounds"]), "slsqp_starts": sum(len(r["runs"]) for r in cell["rounds"]),
               "local_geometry_evaluations": sum(r["geometry_evaluations"] for r in cell["rounds"]),
               "invalid_geometry_evaluations": sum(r["invalid_geometry_evaluations"] for r in cell["rounds"]),
               "transfer_rebuilds": sum(len(r["transfers"]) for r in cell["rounds"]),
               "ranked_finalist_checks": sum(len(r["checks"]) for r in cell["rounds"]),
               "delta1_degrees": delta,
               "delta2_degrees": w["parameters"].get("delta2_degrees", 0.0) if w else None,
               "winning_source": w["source"]["type"] if w else None,
               **measurement}


def save_plot(report, path):
    fig, ax = plt.subplots(figsize=(10, 5.15), layout="constrained")
    styles = (("o", "#214c78"), ("s", "#ae4b25"), ("^", "#177568"))
    for family, (marker, color) in zip(report["family_order"], styles):
        rows = [c for c in report["cells"] if c["family"] == family]
        points = sorted({(100 * c["winner"]["folded_footprint"], 100 * c["winner"]["worst_coverage"]["value"])
                         for c in rows if c["winner"]})
        if points:
            ax.plot(*zip(*points), color=color, marker=marker, markersize=7, alpha=.87, lw=1.45, label=LABELS[family])
    for cap in (x for x in report["caps_cm2"] if x is not None):
        ax.axvline(cap, linestyle=":", color="#778292", alpha=.55, linewidth=.85)
        ax.text(cap, .97, f"{cap:g}", transform=ax.get_xaxis_transform(), ha="center", va="top", color="#4a5260", fontsize=8)
    ax.axhline(38, color="#665a4d", linestyle="--", alpha=.65, linewidth=1, label="38% coverage")
    ax.set_xlabel("Actual folded footprint (cm²)")
    ax.set_ylabel("Verified worst sampled coverage (%)")
    ax.grid(axis="y", alpha=.19)
    ax.margins(x=.08, y=.2)
    ax.legend(loc="lower right", framealpha=.95, fontsize=9)
    ax.set_title("4 × 4 Miura compactness and coverage · 1,075 cm² sheet cap", weight="bold")
    fig.supxlabel("Vertical guides mark the tested footprint caps. Lines connect the verified designs found in each family.",
                  fontsize=9)
    fig.savefig(path, dpi=190)
    plt.close(fig)


def save_outputs(report, root):
    root.mkdir(parents=True, exist_ok=True)
    report["runtime"] = {"python": platform.python_version(), "upstream_commit": UPSTREAM_COMMIT,
                         **{p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib")}}
    with (root / "report.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")
    write_csv(root / "summary.csv", summary_rows(report))
    (root / "reproduce.txt").write_text(REPRODUCTION + "\n", encoding="utf-8")
    save_plot(report, root / "tradeoff.png")
