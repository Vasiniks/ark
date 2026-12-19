"""Frame rendering (observation only; never writes state).

Atoms are dots coloured by type with a fixed palette, bonds are grey lines, vents
a faint warm tint. White background. PNG frames, GIF via Pillow, MP4 via ffmpeg
when it is on PATH.
"""
from __future__ import annotations

import os
import shutil
import subprocess

import numpy as np
from PIL import Image, ImageDraw

# Fixed palette (Okabe–Ito plus two), indexed by type.
PALETTE = [
    (0, 114, 178), (230, 159, 0), (0, 158, 115), (204, 121, 167),
    (86, 180, 233), (213, 94, 0), (240, 228, 66), (90, 90, 90),
]
BOND = (110, 110, 110)
VENT = (255, 228, 205)
TEXT = (60, 60, 60)


def draw_frame(pos, types, bonds, L, vents=None, size=640, label="") -> Image.Image:
    s = size / L
    img = Image.new("RGB", (size, size), (255, 255, 255))
    d = ImageDraw.Draw(img)
    if vents is not None:
        for v in vents:
            cx, cy, R = v[0] * s, v[1] * s, v[2] * s
            for ox in (-size, 0, size):
                for oy in (-size, 0, size):
                    d.ellipse([cx + ox - R, cy + oy - R, cx + ox + R, cy + oy + R], fill=VENT)
    i_idx, slot = np.nonzero(bonds >= 0)
    j_idx = bonds[i_idx, slot]
    m = i_idx < j_idx
    for i, j in zip(i_idx[m], j_idx[m]):
        dx = pos[j] - pos[i]
        dx -= L * np.rint(dx / L)
        x0, y0 = pos[i] * s
        d.line([x0, y0, x0 + dx[0] * s, y0 + dx[1] * s], fill=BOND, width=max(1, int(s * 0.15)))
    rad = max(1.5, 0.42 * s)
    for (x, y), t in zip(pos * s, types):
        c = PALETTE[int(t) % len(PALETTE)]
        d.ellipse([x - rad, y - rad, x + rad, y + rad], fill=c)
    if label:
        d.rectangle([0, 0, 8 + 7 * len(label), 16], fill=(255, 255, 255))
        d.text((4, 3), label, fill=TEXT)
    return img


def write_gif(frame_paths, out_path, fps=12):
    if not frame_paths:
        return None
    frames = [Image.open(p).convert("P", palette=Image.ADAPTIVE, colors=64) for p in frame_paths]
    frames[0].save(out_path, save_all=True, append_images=frames[1:], duration=int(1000 / fps), loop=0,
                   optimize=True)
    return out_path


def write_mp4(frames_dir, out_path, fps=12):
    ff = shutil.which("ffmpeg")
    if ff is None:
        return None
    cmd = [ff, "-y", "-loglevel", "error", "-framerate", str(fps), "-i", os.path.join(frames_dir, "frame_%06d.png"),
           "-pix_fmt", "yuv420p", "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", out_path]
    try:
        subprocess.run(cmd, check=True, timeout=600)
        return out_path
    except Exception:
        return None
