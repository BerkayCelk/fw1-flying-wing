#!/usr/bin/env python3
"""Render docs/hero.png from the FlightGear visual model (sim/FW1/Models/FW1.ac).

Run:  uv run --no-project --with pyvista --with pillow python docs/render_hero.py
"""
from pathlib import Path

import numpy as np
import pyvista as pv
from PIL import Image, ImageChops

ROOT = Path(__file__).resolve().parent.parent
COLORS = {"BODY": "#d9dde2", "ELEVON_L": "#e8892b", "ELEVON_R": "#e8892b", "PROP": "#2a2a2a"}


def load_ac(path):
    """Minimal AC3D reader: {object name: PolyData}, converted back to CAD axes."""
    objects, name, verts, faces = {}, None, None, None
    lines = iter(path.read_text().splitlines())
    for line in lines:
        key, _, rest = line.partition(" ")
        if key == "OBJECT":
            name, verts, faces = None, None, []
        elif key == "name":
            name = rest.strip().strip('"')
        elif key == "numvert":
            verts = np.array([next(lines).split() for _ in range(int(rest))], dtype=float)
        elif key == "refs":
            n = int(rest)
            faces += [n] + [int(next(lines).split()[0]) for _ in range(n)]
        elif key == "kids" and verts is not None:
            x, y, z = verts.T                       # AC3D is Y-up: (x, z, -y)
            objects[name] = pv.PolyData(np.column_stack([x, -z, y]), np.array(faces))
    return objects


def main():
    pl = pv.Plotter(off_screen=True, window_size=(1600, 800))
    pl.set_background("white")
    for name, mesh in load_ac(ROOT / "sim/FW1/Models/FW1.ac").items():
        mesh = mesh.clean().compute_normals(split_vertices=True, feature_angle=25)
        pl.add_mesh(mesh, color=COLORS.get(name, "#d9dde2"), smooth_shading=True, specular=0.15)
        print(name, mesh.n_cells, np.round(mesh.bounds, 3))
    pl.camera_position = [(-1.35, 1.15, 0.95), (0.21, 0.0, 0.03), (0, 0, 1)]
    pl.camera.zoom(1.25)
    pl.enable_anti_aliasing("ssaa")
    image = Image.fromarray(pl.screenshot(return_img=True))
    box = ImageChops.difference(image, Image.new("RGB", image.size, "white")).getbbox()
    image.crop((box[0] - 40, box[1] - 40, box[2] + 40, box[3] + 40)).save(ROOT / "docs/hero.png")


if __name__ == "__main__":
    main()
