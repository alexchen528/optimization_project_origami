"""Render the saved material-threshold designs side by side without optimizing."""

import argparse
from dataclasses import dataclass
from functools import lru_cache
from itertools import groupby
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from matplotlib import get_data_path
from PIL import Image, ImageDraw, ImageFont

from folding_demo.adapter import MiuraDemo
from folding_demo.evaluate import parameters_vector
from folding_demo.geometry import check_geometry, projected_dimensions

SOURCE = Path("outputs/material_threshold_study/report.json")
OUTPUT = Path("outputs/material_threshold_animation")
WIDTH, HEIGHT = 1600, 900
FPS, AA = 24, 2
CENTERS = (415, 1185)
OBLIQUE_HEIGHT, TOP_HEIGHT = 500, 414
BACKGROUND = "#f2f5f7"
INK = "#182b40"
MUTED = "#40576d"
STYLES = (
    ("#22628c", "#74b1d4", "#4289b8", "#1b4967"),
    ("#9b462a", "#ecab86", "#d77f56", "#743820"),
)
FONT_DIR = Path(get_data_path()) / "fonts" / "ttf"


@dataclass
class Design:
    title: str
    subtitle: str
    model: MiuraDemo
    folded_spans: tuple
    folded_area: float
    oblique: dict
    oblique_center: np.ndarray
    top: np.ndarray


def timeline():
    """Hold the exact 0°, 90° and 180° engine activations at 24 fps."""
    def transition(start, end, frames):
        positions = np.arange(1, frames + 1) / (frames + 1)
        eased = (1 - np.cos(np.pi * positions)) / 2
        return [(float(g), "folding") for g in start + (end - start) * eased]

    return ([(0.0, "flat")] * 15 + transition(0, np.pi / 2, 78)
            + [(np.pi / 2, "deployed")] * 30 + transition(np.pi / 2, np.pi, 84)
            + [(np.pi, "folded")] * 9 + [(np.pi, "comparison")] * 84)


def camera_basis():
    rotation, elevation = np.deg2rad([20.0, 43.0])
    right = np.array([np.cos(rotation), np.sin(rotation), 0.])
    up = np.array([-np.sin(rotation) * np.sin(elevation),
                   np.cos(rotation) * np.sin(elevation), np.cos(elevation)])
    return np.array([right, up, np.cross(right, up)]).T


def load_designs(report_path, frames):
    report = json.loads(report_path.read_text(encoding="utf-8"))
    large = next(r["design"] for r in report["references"]
                 if r["cap_cm2"] == 1085 and r["task"] == "minimize_footprint_at_38_percent")
    compact = next(r["winner"] for r in report["cases"] if r["coverage_requirement"] == .38)
    names = (("1,085 cm² sheet budget", "Saved large-package design"),
             ("Minimum-material design", "38% deployed coverage"))
    designs = []
    for (title, subtitle), saved in zip(names, (large, compact)):
        model = MiuraDemo(*parameters_vector(saved["parameters"]))
        states = {gamma: model.fold(gamma) for gamma in sorted({g for g, _ in frames})}
        for v in states.values():
            check_geometry(model.flat_vertices, v, model.faces)
        folded = states[np.pi]
        dims = projected_dimensions(folded)
        if not np.isclose(dims["projected_rectangle_area"], saved["folded_footprint"], atol=1e-10, rtol=0):
            raise ValueError(f"{title} does not reproduce its saved folded footprint")
        oblique = {g: 10 * v @ camera_basis() for g, v in states.items()}
        whole_view = np.concatenate(list(oblique.values()))[:, :2]
        center = (whole_view.max(axis=0) + whole_view.min(axis=0)) / 2
        top = 10 * folded
        top = top - (top.max(axis=0) + top.min(axis=0)) / 2
        spans = tuple(10 * dims[k] for k in ("projected_width", "projected_length"))
        designs.append(Design(title, subtitle, model, spans, 100 * dims["projected_rectangle_area"],
                              oblique, center, top))
    return designs


@lru_cache(maxsize=None)
def font(size, bold=False):
    name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    return ImageFont.truetype(str(FONT_DIR / name), size * AA)


def text(draw, x, y, value, size, *, color=INK, bold=False, anchor="mm"):
    draw.text((x * AA, y * AA), value, fill=color, font=font(size, bold), anchor=anchor)


def shape(draw, coords, *, fill=None, outline=None, width=1, radius=None):
    scaled = [c * AA for c in coords]
    if radius:
        draw.rounded_rectangle(scaled, radius * AA, fill=fill, outline=outline, width=width * AA)
    else:
        draw.rectangle(scaled, fill=fill, outline=outline, width=width * AA)


def camera_scales(designs):
    sweep = np.max([np.ptp(np.concatenate(tuple(d.oblique.values()))[:, :2], axis=0) for d in designs], axis=0)
    flat = np.max([np.ptp(d.top[:, :2], axis=0) for d in designs], axis=0)
    return float(np.min(np.array([630, 464]) / sweep)), float(np.min(np.array([594, 246]) / flat))


def draw_model(draw, vertices, faces, center_screen, scale, style, comparison):
    cx, cy = center_screen
    points = vertices[:, :2] * [scale, -scale] + [cx, cy]
    if (np.max(abs(points[:, 0] - cx)) > 327
            or np.max(abs(points[:, 1] - cy)) > (128 if comparison else 239)):
        raise ValueError("A projected design is outside the shared camera framing")
    accents = style[1:3]
    edge = style[3]
    depths = vertices[faces, 2].mean(axis=1)
    for i in np.argsort(depths, kind="stable"):
        row, column = divmod(int(i), 4)
        pts = [tuple(p * AA) for p in points[faces[i]]]
        draw.polygon(pts, fill=accents[(row + column) % 2])
        draw.line([*pts, pts[0]], fill=edge, width=2 * AA, joint="curve")
    if comparison:
        high, low = points.max(axis=0), points.min(axis=0)
        # Draw projected creases throughout the zero-thickness stack in top view.
        for face in faces:
            pts = [tuple(p * AA) for p in points[face]]
            draw.line([*pts, pts[0]], fill=(*bytes.fromhex(edge[1:]), 106), width=AA)
        shape(draw, [*low, *high], outline=style[0], width=4)


def render_frame(designs, scales, gamma, phase):
    comparison = phase == "comparison"
    scale = scales[1 if comparison else 0]
    image = Image.new("RGB", (WIDTH * AA, HEIGHT * AA), BACKGROUND)
    draw = ImageDraw.Draw(image, "RGBA")
    text(draw, 54, 67, "Two 4 × 4 Miura designs", 48, bold=True, anchor="lm")
    status = {"flat": "Flat  ·  0°", "deployed": "Deployed  ·  90°",
              "folded": "Fully folded  ·  180°", "comparison": "Fully folded  ·  180°"}.get(
                  phase, f"Activation  ·  {np.rad2deg(gamma):.0f}°")
    shape(draw, (1173, 43, 1547, 94), fill="#e2ebf2", radius=14)
    text(draw, 1360, 68, status, 27, bold=True)
    for d, center, style in zip(designs, CENTERS, STYLES):
        shape(draw, (center-361, 130, center+361, 809), fill="#ffffff", outline="#d4dfe7", width=2, radius=22)
        shape(draw, (center-25, 154, center+25, 161), fill=style[0], radius=3)
        text(draw, center, 200, d.title, 36, bold=True)
        text(draw, center, 244, d.subtitle, 25, color=MUTED)
        if comparison:
            draw_model(draw, d.top, d.model.faces, (center, TOP_HEIGHT), scale, style, True)
            shape(draw, (center-293, 573, center+293, 575), fill="#dbe4eb")
            text(draw, center, 635, f"{d.folded_spans[0]:.2f} × {d.folded_spans[1]:.2f} cm", 36)
            text(draw, center, 730, f"{d.folded_area:.2f} cm²", 64, color=style[0], bold=True)
        else:
            vertices = d.oblique[gamma].copy()
            vertices[:, :2] -= d.oblique_center
            draw_model(draw, vertices, d.model.faces, (center, OBLIQUE_HEIGHT+20), scale, style, False)
    # A single scale bar applies to both cards, including the shared top-down zoom.
    left = 800 - 5 * scale
    right = 800 + 5 * scale
    draw.line((left*AA, 844*AA, right*AA, 844*AA), fill=MUTED, width=2*AA)
    for x in (left, right):
        draw.line((x*AA, 839*AA, x*AA, 849*AA), fill=MUTED, width=2*AA)
    text(draw, 800, 871, "10 cm", 22, color=MUTED)
    return image.resize((WIDTH, HEIGHT), Image.Resampling.LANCZOS)


def render_groups(designs, scale, frames, *, render=render_frame):
    for (gamma, phase), same in groupby(frames):
        yield render(designs, scale, gamma, phase), len(list(same))


def save_mp4(ffmpeg, path, designs, scales, frames, *, render=render_frame):
    args = [ffmpeg, "-hide_banner", "-loglevel", "error", "-y", "-f", "rawvideo",
            "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS), "-i", "-",
            "-an", "-c:v", "libx264", "-crf", "17", "-pix_fmt", "yuv420p",
            "-movflags", "+faststart", str(path)]
    process = subprocess.Popen(args, stdin=subprocess.PIPE)
    try:
        with process.stdin as stream:
            for frame, count in render_groups(designs, scales, frames, render=render):
                pixels = frame.tobytes()
                for _ in range(count):
                    stream.write(pixels)
    finally:
        status = process.wait()
    if status:
        raise subprocess.CalledProcessError(status, args)


def save_gif(path, designs, scales, frames, *, render=render_frame):
    images, durations = [], []
    time_ms = 0
    frame_index = 0
    for frame, count in render_groups(designs, scales, frames, render=render):
        images.append(frame.quantize(colors=128))
        frame_index += count
        # GIF delays have 10 ms resolution. Round elapsed time cumulatively.
        next_time_ms = round(frame_index * 100 / FPS) * 10
        durations.append(next_time_ms - time_ms)
        time_ms = next_time_ms
    images[0].save(path, save_all=True, append_images=images[1:], duration=durations, loop=0)


def main():
    from folding_demo.output_paths import protect_inputs

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--ffmpeg", help="Path to an FFmpeg binary with libx264 (defaults to PATH)")
    args = parser.parse_args()
    protect_inputs(args.output_dir, ("folding_comparison.mp4", "folding_comparison.gif", "final_comparison.png"),
                   (args.source,))
    frames = timeline()
    designs = load_designs(args.source, frames)
    scales = camera_scales(designs)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    ffmpeg = args.ffmpeg or shutil.which("ffmpeg")
    with TemporaryDirectory(dir=args.output_dir) as tmp:
        movie = Path(tmp) / "folding_comparison.mp4"
        encoded = False
        if ffmpeg:
            try:
                save_mp4(ffmpeg, movie, designs, scales, frames)
                encoded = True
            except (OSError, subprocess.CalledProcessError) as error:
                print(f"MP4 encoding unavailable ({error}). Exporting GIF.")
        if not encoded:
            movie = movie.with_suffix(".gif")
            save_gif(movie, designs, scales, frames)
        destination = args.output_dir / movie.name
        movie.replace(destination)
    still = args.output_dir / "final_comparison.png"
    render_frame(designs, scales, *frames[-1]).save(still)
    print(f"{destination} ({len(frames) / FPS:.1f} seconds, {WIDTH}×{HEIGHT})")
    print(still)


if __name__ == "__main__":
    main()
