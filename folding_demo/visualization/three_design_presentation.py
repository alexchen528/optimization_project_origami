"""Render the audited Miura pair and the boundary-angle study's G winner."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, ImageDraw

from folding_demo.config import UniformMiuraConfig
from folding_demo.evaluate import model_from_parameters
from folding_demo.geometry import TOLERANCE, check_geometry, projected_dimensions
from folding_demo.output_paths import protect_inputs
from folding_demo.studies.rffqm_modes.rffqm_design_space_outputs import evaluation
from .flat_crease_comparison import SUMMARY as AUDIT, load_designs, mesh_edges
from .material_threshold_animation import (
    AA, HEIGHT, INK, MUTED, STYLES, WIDTH, camera_basis, draw_model,
    save_gif, save_mp4, shape, text, timeline,
)

BOUNDARY_STUDY = Path("outputs/rffqm_boundary_angles/verification.json")
OUTPUT = Path("outputs/three_design_presentation")
TITLES = ("Uniform Miura", "One-angle Miura", "Boundary design G")
SLUGS = ("uniform_miura", "one_angle_miura", "boundary_design_g")
PALETTE = (*STYLES, ("#2b6949", "#a5cfaf", "#74ae85", "#25543d"))
EXPECTED_AREAS = (115.40, 97.93, 86.06)
CM = UniformMiuraConfig.centimeters_per_unit
FLAT, DEPLOYED, FOLDED = 0., np.pi / 2, np.pi
STATES = (
    (FLAT, "flat_0deg", ("Flat sheet",)),
    (DEPLOYED, "deployed_90deg", ("Nominally", "deployed")),
    (FOLDED, "folded_180deg", ("Fully folded",)),
)
GRID = "three_design_comparison.png"
MOVIE = "three_design_folding"
RULE = "#d9e3eb"


@dataclass
class Design:
    faces: np.ndarray
    states: dict
    area: float


@dataclass
class Motion:
    design: Design
    views: dict
    center: np.ndarray
    rectangle: np.ndarray


def rebuild_designs(gammas):
    report = json.loads(BOUNDARY_STUDY.read_text(encoding="utf-8"))
    selected, = [cell["winner"] for cell in report["families"] if cell["family"] == "G"]
    if not selected or not selected["passed"]:
        raise ValueError("Expected the verified G winner")
    boundary_model = model_from_parameters(evaluation(selected)["parameters"])
    models = (*load_designs(AUDIT), boundary_model)
    designs = []
    for model, title, expected in zip(models, TITLES, EXPECTED_AREAS, strict=True):
        states = {}
        for gamma in sorted(gammas):
            vertices = model.fold(gamma)
            check_geometry(model.flat_vertices, vertices, model.faces)
            if gamma in (FLAT, FOLDED) and np.max(abs(vertices[:, 2])) > TOLERANCE:
                raise ValueError(f"{title} does not lie in the anchor XY plane at the endpoint")
            states[gamma] = CM * vertices
        area = projected_dimensions(states[FOLDED])["projected_rectangle_area"]
        if round(area, 2) != expected:
            raise ValueError(f"{title} produced {area:.8f} cm², expected {expected:.2f} cm²")
        designs.append(Design(model.faces, states, area))
    if not np.isclose(designs[-1].area, selected["footprint"] * CM**2, rtol=0, atol=1e-8):
        raise ValueError("The rebuilt G design differs from the selected study winner")
    return designs


def xy_midpoint(vertices):
    xy = vertices[:, :2]
    return (xy.min(axis=0) + xy.max(axis=0)) / 2


def shared_scale(views, size):
    span = np.max([np.ptp(v[:, :2], axis=0) for v in views], axis=0)
    return float(np.min(np.asarray(size) / span))


def screen_points(xy, center, scale):
    return (xy * [scale, -scale] + center) * AA


def draw_flat_sheet(draw, vertices, faces, center, scale, style):
    points = screen_points(vertices[:, :2], center, scale)
    boundary, creases = mesh_edges(faces)
    for i, face in enumerate(faces):
        row, column = divmod(i, 4)
        draw.polygon(list(map(tuple, points[face])), fill=style[1 + (row + column) % 2])
    for edges, width in ((creases, AA), (boundary, 2 * AA)):
        for i, j in edges:
            draw.line([tuple(points[i]), tuple(points[j])], fill=style[3], width=width)


def draw_scale(draw, x, y, scale, *, center=False):
    width = 10 * scale
    left = x - width / 2 if center else x
    right = left + width
    draw.line((left * AA, y * AA, right * AA, y * AA), fill=MUTED, width=2 * AA)
    for tick in (left, right):
        draw.line((tick * AA, (y-5) * AA, tick * AA, (y+5) * AA), fill=MUTED, width=2 * AA)
    text(draw, x, y+18, "10 cm", 17, color=MUTED, anchor="mm" if center else "lm")


def draw_result(draw, x, y, design, baseline, color, *, large=False):
    text(draw, x, y, f"{design.area:.2f} cm²", 50 if large else 38, color=color, bold=True)
    saving = 100 * (1 - design.area / baseline)
    if saving > 0:
        text(draw, x, y+41 if large else y+34, f"{saving:.2f}% smaller than uniform", 21, color=MUTED)


def export_grid(designs, output):
    height = 1004
    centers = (452, 888, 1324)
    row_height = 270
    image = Image.new("RGB", (WIDTH * AA, height * AA), "white")
    draw = ImageDraw.Draw(image, "RGBA")
    text(draw, 50, 58, "Three optimized 4×4 origami designs", 50, bold=True, anchor="lm")
    text(draw, 50, 135, "Engine input", 23, color=MUTED, bold=True, anchor="lm")
    for x, title, style in zip(centers, TITLES, PALETTE, strict=True):
        text(draw, x, 135, title, 30, color=style[0], bold=True)
    shape(draw, (232, 173, 233, 982), fill=RULE)

    for row, (gamma, state, label) in enumerate(STATES):
        top = 172 + row * row_height
        shape(draw, (50, top, 1545, top+1), fill=RULE)
        text(draw, 50, top+75, f"{np.rad2deg(gamma):.0f}°", 45, bold=True, anchor="lm")
        for i, line in enumerate(label):
            text(draw, 50, top+116+25*i, line, 22, color=MUTED, anchor="lm")
        projection = camera_basis() if gamma == DEPLOYED else np.eye(3)
        views = [design.states[gamma] @ projection for design in designs]
        scale = shared_scale(views, (374, 145 if gamma == FOLDED else 230))
        draw_scale(draw, 52, top+195, scale)
        for x, design, view, style in zip(centers, designs, views, PALETTE, strict=True):
            vertices = view.copy()
            vertices[:, :2] -= xy_midpoint(view)
            center = (x, top + (99 if gamma == FOLDED else 135))
            if gamma == FLAT:
                draw_flat_sheet(draw, vertices, design.faces, center, scale, style)
            else:
                draw_model(draw, vertices, design.faces, center, scale, style, gamma == FOLDED)
            if gamma == FOLDED:
                draw_result(draw, x, top+187, design, designs[0].area, style[0])
        # The individual exports retain the exact grid scale and orientation.
        for x, slug in zip(centers, SLUGS, strict=True):
            crop = tuple(n * AA for n in (x-207, top+4, x+207, top+row_height-4))
            image.crop(crop).save(output / f"{slug}_{state}.png", dpi=(300, 300))
    image.save(output / GRID, dpi=(300, 300))


def build_motion(designs):
    camera = camera_basis()
    motions, sweeps = [], []
    for design in designs:
        views = {gamma: vertices @ camera for gamma, vertices in design.states.items()}
        sweep = np.concatenate(tuple(views.values()))
        center = xy_midpoint(sweep)
        xy = design.states[FOLDED][:, :2]
        (x0, y0), (x1, y1) = xy.min(axis=0), xy.max(axis=0)
        corners = np.array(((x0, y0, 0), (x1, y0, 0), (x1, y1, 0), (x0, y1, 0)))
        # Project the XY rectangle measured in the anchor frame with the fixed camera.
        rectangle = (corners @ camera)[:, :2] - center
        motions.append(Motion(design, views, center, rectangle))
        sweeps.append(sweep)
    return motions, shared_scale(sweeps, (438, 415))


def render_motion(motions, scale, gamma, _phase):
    image = Image.new("RGB", (WIDTH * AA, HEIGHT * AA), "white")
    draw = ImageDraw.Draw(image, "RGBA")
    text(draw, 800, 69, "Three optimized 4×4 origami designs", 50, bold=True)
    labels = {FLAT: "0° · Flat sheet", DEPLOYED: "90° · Nominally deployed",
              FOLDED: "180° · Fully folded"}
    angle = labels.get(gamma, f"{np.rad2deg(gamma):.1f}°")
    shape(draw, (574, 116, 1026, 167), fill="#edf3f8", radius=24)
    text(draw, 800, 142, f"Input {angle}", 27, bold=True)
    for x in (539, 1061):
        shape(draw, (x, 200, x+1, 813), fill=RULE)
    for x, title, motion, style in zip((278, 800, 1322), TITLES, motions, PALETTE, strict=True):
        text(draw, x, 215, title, 31, color=style[0], bold=True)
        center = (x, 482)
        vertices = motion.views[gamma].copy()
        vertices[:, :2] -= motion.center
        draw_model(draw, vertices, motion.design.faces, center, scale, style, False)
        if gamma == FOLDED:
            rectangle = list(map(tuple, screen_points(motion.rectangle, center, scale)))
            draw.line([*rectangle, rectangle[0]], fill=style[0], width=3 * AA, joint="curve")
            draw_result(draw, x, 735, motion.design, motions[0].design.area, style[0], large=True)
    draw_scale(draw, 800, 850, scale, center=True)
    return image.resize((WIDTH, HEIGHT), Image.Resampling.LANCZOS)


def export_motion(designs, frames, output, ffmpeg):
    motions, scale = build_motion(designs)
    with TemporaryDirectory(dir=output) as workspace:
        if ffmpeg:
            video = Path(workspace) / f"{MOVIE}.mp4"
            try:
                save_mp4(ffmpeg, video, motions, scale, frames, render=render_motion)
                return video.replace(output / video.name)
            except (OSError, subprocess.CalledProcessError) as error:
                print(f"MP4 encoding unavailable ({error}). Exporting GIF.")
        video = Path(workspace) / f"{MOVIE}.gif"
        save_gif(video, motions, scale, frames, render=render_motion)
        return video.replace(output / video.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--ffmpeg", help="Path to an FFmpeg binary with libx264 (defaults to PATH)")
    args = parser.parse_args()
    output = args.output_dir
    panel_names = tuple(f"{slug}_{state}.png" for slug in SLUGS for _, state, _ in STATES)
    protect_inputs(output, (GRID, *panel_names, f"{MOVIE}.mp4", f"{MOVIE}.gif"), (AUDIT, BOUNDARY_STUDY))
    frames = timeline()
    designs = rebuild_designs({gamma for gamma, _ in frames})
    for title, design in zip(TITLES, designs, strict=True):
        print(f"{title}: {design.area:.8f} cm²")
    output.mkdir(parents=True, exist_ok=True)
    export_grid(designs, output)
    movie = export_motion(designs, frames, output, args.ffmpeg or shutil.which("ffmpeg"))
    print(output / GRID)
    print(movie)


if __name__ == "__main__":
    main()
