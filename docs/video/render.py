#!/usr/bin/env python3
"""Render the project video from the CAD parts and the logged JSBSim flight.

  render.py shard K N     render every N-th frame starting at K
  render.py still F ...   render single frames for checking
  render.py encode        build docs/video/fw1.mp4 and docs/video/fw1.webp
See docs/video/README.md for the full sequence.
"""
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
BUILD, FRAMES = HERE / "build", HERE / "build" / "frames"
W, H, FPS = 1280, 720, 30
ORBIT, EXPLODE, FLIGHT = 120, 180, 510                   # frames per scene
TOTAL = ORBIT + EXPLODE + FLIGHT
INK, MUTED = (24, 32, 42), (84, 96, 110)
CG = np.array([0.18869, 0.0, -0.0028])
HINGE_IN, HINGE_OUT = np.array([0.247611, 0.175, 0.00846]), np.array([0.420892, 0.665, 0.011381])

COLORS = {"WING": "#dfe3e8", "CENTER": "#c3ccd6", "ELEVON_ROD": "#23272d", "ELEVON": "#ee8a2a", "FIN": "#2f4b7c",
          "POD": "#c3ccd6", "HATCH": "#8f9cab", "SPAR_JOINER": "#ee8a2a", "SPAR_TUBE": "#23272d",
          "MOTOR_": "#4b5560", "MOTOR": "#b5483a", "BATTERY": "#3c6fb0", "ESC": "#3f8f5f", "FC": "#3f8f5f",
          "GPS": "#3f8f5f", "SERVO": "#3f8f5f", "CAMERA": "#23272d", "PIN": "#23272d", "BOLT": "#23272d"}


def font(size, bold=False):
    names = (["Inter-SemiBold.ttf", "DejaVuSans-Bold.ttf"] if bold else ["Inter-Regular.ttf", "DejaVuSans.ttf"])
    folders = [Path.home() / ".local/share/fonts/inter", Path("/usr/share/fonts/truetype/dejavu")]
    for folder, name in ((f, n) for n in names for f in folders):
        if (folder / name).exists():
            return ImageFont.truetype(str(folder / name), size)
    return ImageFont.load_default(size)


def ease(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * (3 - 2 * x)


def explode_offset(name):
    """Displacement of a part (m, CAD axes) in the fully exploded view."""
    side = -1 if "_L" in name and name not in ("HATCH_L",) else 1
    if name.startswith(("CENTER", "WING", "ELEVON", "FIN", "SERVO", "SPAR_TUBE", "PIN", "BOLT")):
        step = 0.05
        for key, value in (("S1", 0.13), ("S2", 0.21), ("S3", 0.29), ("ELEVON_L_1", 0.13), ("ELEVON_R_1", 0.13),
                           ("_2", 0.21), ("_3", 0.29), ("FIN_", 0.37), ("SERVO", 0.13), ("SPAR_TUBE", 0.21),
                           ("ELEVON_ROD", 0.21), ("PIN_J1", 0.17), ("PIN_J2", 0.25), ("PIN_ROOT", 0.09), ("PIN_FIN", 0.33)):
            if key in name:
                step = value
        aft = 0.10 if name.startswith("ELEVON") else 0.0
        up = {"SPAR_TUBE": 0.10, "ELEVON_ROD": 0.05, "SERVO": -0.07, "FIN": 0.05}
        return np.array([aft, side * step, next((v for k, v in up.items() if name.startswith(k)), 0.0)])
    fixed = {"SPAR_JOINER": (0, 0, 0.16), "MOTOR_MOUNT": (0.09, 0, 0.05), "MOTOR_PLATE": (0.15, 0, 0.05),
             "MOTOR": (0.21, 0, 0.05), "PROP": (0.28, 0, 0.05), "POD_F": (-0.10, 0, -0.17), "POD_R": (0, 0, -0.17),
             "HATCH_F": (-0.10, 0, -0.33), "HATCH_R": (0, 0, -0.33), "BATTERY": (0, 0, -0.25), "ESC": (0, 0.09, -0.25),
             "FC": (-0.10, 0, -0.25), "GPS": (-0.05, 0, 0.10), "CAMERA": (-0.17, 0, -0.17)}
    return np.array(fixed[name], dtype=float)


def rotation(axis, angle):
    x, y, z = np.asarray(axis) / np.linalg.norm(axis)
    K = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + math.sin(angle) * K + (1 - math.cos(angle)) * K @ K


def matrix(R=np.eye(3), t=np.zeros(3)):
    M = np.eye(4)
    M[:3, :3], M[:3, 3] = R, t
    return M


def hinge(side, angle):
    """Elevon rotation about its hinge line; positive = trailing edge down."""
    a, b = HINGE_IN * [1, side, 1], HINGE_OUT * [1, side, 1]
    R = rotation((b - a) * side, angle)
    return matrix(R, a - R @ a)


class Stage:
    def __init__(self):
        self.pl = pv.Plotter(off_screen=True, window_size=(W, H), lighting="none")
        self.pl.set_background("#f4f6f8", top="#c9d8e6")
        for pos, power in (((-3, 2, 6), 0.85), ((-2, -5, 1.5), 0.35), ((4, 1, -2), 0.25)):
            self.pl.add_light(pv.Light(position=pos, focal_point=(0, 0, 0), intensity=power, light_type="scene light"))
        self.parts = {}
        data = np.load(BUILD / "parts.npz")
        for key in data.files:
            if key.endswith(".v"):
                name = key[:-2]
                faces = data[name + ".f"]
                self.add(name, pv.PolyData(data[key], np.hstack([np.full((len(faces), 1), 3), faces]).ravel()))
        blades = [pv.Box((0.302, 0.306, -0.009, 0.009, 0.0, 0.114)), pv.Box((0.302, 0.306, -0.009, 0.009, -0.114, 0.0)),
                  pv.Cylinder(center=(0.303, 0, 0), direction=(1, 0, 0), radius=0.011, height=0.02).triangulate()]
        self.add("PROP", blades[0].merge(blades[1]).merge(blades[2]).extract_surface(algorithm=None), "#23272d")
        self.disc = self.pl.add_mesh(pv.Disc(center=(0.305, 0, 0), inner=0.0, outer=0.1143, normal=(1, 0, 0), c_res=64),
                                     color="#39424d", opacity=0.22, lighting=False)
        self.disc.visibility = False
        self.ground = None
        self.pl.enable_anti_aliasing("ssaa")

    def add(self, name, mesh, color=None):
        mesh = mesh.clean().compute_normals(split_vertices=True, feature_angle=28)
        color = color or next(c for k, c in COLORS.items() if name.startswith(k))
        self.parts[name] = self.pl.add_mesh(mesh, color=color, smooth_shading=True, ambient=0.18, diffuse=0.9, specular=0.12)

    def shoot(self, eye, focus, angle, shift=0.0):
        cam = self.pl.camera
        cam.position, cam.focal_point, cam.up, cam.view_angle = tuple(eye), tuple(focus), (0, 0, 1), angle
        cam.SetWindowCenter(shift, 0.0)
        self.pl.renderer.ResetCameraClippingRange()
        self.pl.render()
        return Image.fromarray(self.pl.screenshot(return_img=True)).convert("RGB")

    def studio(self, spread, azimuth, elevation, distance, focus):
        for name, actor in self.parts.items():
            actor.user_matrix = matrix(t=explode_offset(name) * spread)
        direction = np.array([-math.cos(azimuth) * math.cos(elevation), math.sin(azimuth) * math.cos(elevation), math.sin(elevation)])
        return self.shoot(np.array(focus) + distance * direction, focus, 28, shift=-0.2)

    def fly(self, log, i):
        if self.ground is None:
            self.build_ground(log)
        r = log[i]
        cp, sp, ct, st, cy, sy = (f(r[k]) for k in (4, 5, 6) for f in (math.cos, math.sin))
        ned = np.array([[ct * cy, sp * st * cy - cp * sy, cp * st * cy + sp * sy],
                        [ct * sy, sp * st * sy + cp * cy, cp * st * sy - sp * cy],
                        [-st, sp * ct, cp * ct]])
        flip = np.diag([1.0, -1.0, -1.0])                # NED -> north, west, up
        R = flip @ ned @ np.diag([-1.0, 1.0, -1.0])      # CAD (aft, right, up) -> body
        pos = np.array([r[1], -r[2], r[3]])
        body = matrix(R, pos - R @ CG)
        for name, actor in self.parts.items():
            side = -1 if name.startswith("ELEVON_L") or name == "ELEVON_ROD_L" else 1
            actor.user_matrix = body @ hinge(side, r[7] if side < 0 else r[8]) if name.startswith("ELEVON") else body
        self.parts["PROP"].visibility, self.disc.visibility = False, True
        self.disc.user_matrix = body
        lo, hi = max(0, i - 25), min(len(log), i + 26)   # camera follows a smoothed heading
        heading = np.mean(np.unwrap(log[:, 6])[lo:hi])
        back = np.array([-math.cos(heading), math.sin(heading), 0])
        left = np.array([math.sin(heading), math.cos(heading), 0])
        return self.shoot(pos + 3.3 * back + 1.1 * left + [0, 0, 1.35], pos - 0.25 * back + [0, 0, -0.12], 30)

    def build_ground(self, log):
        size, cells = 1200.0, 120
        tile = Image.new("RGB", (4096, 4096), (150, 171, 140))
        draw = ImageDraw.Draw(tile)
        rng = np.random.default_rng(1)
        step = 4096 / cells
        for a in range(cells):
            for b in range(cells):
                s = int(rng.integers(-7, 8))
                draw.rectangle([a * step, b * step, (a + 1) * step, (b + 1) * step], fill=(150 + s, 171 + s, 140 + s))
        for a in range(cells + 1):
            c = (196, 208, 188) if a % 5 else (222, 230, 215)
            draw.line([a * step, 0, a * step, 4096], fill=c, width=2)
            draw.line([0, a * step, 4096, a * step], fill=c, width=2)
        center = (log[:, 1].mean(), -log[:, 2].mean(), 0)
        plane = pv.Plane(center=center, i_size=size, j_size=size, i_resolution=1, j_resolution=1)
        texture = pv.Texture(np.asarray(tile))
        texture.interpolate, texture.mipmap = True, False
        self.ground = self.pl.add_mesh(plane, texture=texture, lighting=False)


def caption(image, title, line, fade=1.0, panel=False):
    layer = Image.new("RGBA", image.size, (0, 0, 0, 0))
    draw = ImageDraw.Draw(layer)
    alpha = int(255 * ease(fade))
    if panel:
        width = max(font(40, True).getlength(title), font(23).getlength(line))
        draw.rounded_rectangle([44, 34, 44 + width + 36, 140], 10, fill=(255, 255, 255, int(alpha * 0.88)))
    draw.text((62 if panel else 56, 44), title, font=font(40, True), fill=INK + (alpha,))
    draw.text((63 if panel else 57, 98), line, font=font(23), fill=MUTED + (alpha,))
    return Image.alpha_composite(image.convert("RGBA"), layer).convert("RGB")


def readout(image, r):
    layer = Image.new("RGBA", image.size, (0, 0, 0, 0))
    draw = ImageDraw.Draw(layer)
    draw.rounded_rectangle([44, H - 118, 44 + 800, H - 38], 10, fill=(255, 255, 255, 225))
    items = [("Airspeed", "%.1f m/s" % r[10]), ("Altitude", "%.1f m" % r[3]), ("Bank", "%.0f°" % (np.degrees(r[4]) + 0.0)),
             ("Angle of attack", "%.1f°" % r[11]), ("Elevons L / R", "%.1f° / %.1f°" % tuple(np.degrees(r[7:9])))]
    for x, (label, value) in zip((66, 206, 336, 446, 622), items):
        draw.text((x, H - 107), label, font=font(16), fill=MUTED + (255,))
        draw.text((x, H - 83), value.replace("-0.0°", "0.0°").replace("-0°", "0°" if value == "-0°" else "-0°").replace("-", "\u2212"),
                  font=font(24, True), fill=INK + (255,))
    return Image.alpha_composite(image.convert("RGBA"), layer).convert("RGB")


def frame(stage, log, n):
    fade = lambda i, count: min(i / 12, (count - 1 - i) / 12, 1.0)
    if n < ORBIT + EXPLODE:
        az = math.radians(52 - 24 * n / (ORBIT + EXPLODE))
        if n < ORBIT:
            spread, i, count = 0.0, n, ORBIT
            text = ("FW-1", "3D-printable flying wing, 1.4 m span, 902 g by calculation")
        else:
            i, count = n - ORBIT, EXPLODE
            spread = ease(i / 50) * (1 - ease((i - 130) / 50))
            text = ("23 printed parts", "Generated from one parameter file with Python and FreeCAD")
        image = stage.studio(spread, az, math.radians(27), 2.5 + 1.25 * spread, (0.2, 0.0, 0.08 - 0.06 * spread))
        return caption(image, *text, fade(i, count) if n else 0.0)
    i = n - ORBIT - EXPLODE
    k = min(i, len(log) - 1)
    image = stage.fly(log, k)
    turn, end = 380, FLIGHT                               # doublet starts at 13.0 s = frame 390
    if i < turn:
        image = caption(image, "Simulated flight in JSBSim", "Autopilot turns at 35° bank, shown in real time", fade(i, turn), True)
    elif i < end - 65:
        image = caption(image, "Elevon pulse, ±3°", "Pitch settles within about a second", fade(i - turn, end - 65 - turn), True)
    else:
        image = caption(image, "Designed and simulated, not yet built", "github.com/BerkayCelk/fw1-flying-wing",
                        min((i - end + 65) / 12, 1.0), True)
    return readout(image, log[k])


def main():
    mode, args = sys.argv[1], [int(a) for a in sys.argv[2:]]
    FRAMES.mkdir(parents=True, exist_ok=True)
    if mode == "encode":
        assert len(list(FRAMES.glob("*.png"))) == TOTAL, "missing frames"
        src = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", str(FRAMES / "%04d.png")]
        subprocess.run(src + ["-c:v", "libx264", "-crf", "20", "-preset", "slow", "-pix_fmt", "yuv420p",
                              "-movflags", "+faststart", str(HERE / "fw1.mp4")], check=True)
        subprocess.run(src + ["-vf", "fps=15,scale=800:-1:flags=lanczos", "-c:v", "libwebp_anim", "-quality", "62",
                              "-compression_level", "4", "-loop", "0", str(HERE / "fw1.webp")], check=True)
        return
    todo = args if mode == "still" else range(args[0], TOTAL, args[1])
    log, stage = np.load(BUILD / "flight.npz")["rows"], Stage()
    for n in todo:
        frame(stage, log, n).save(FRAMES / ("%04d.png" % n), compress_level=1)


if __name__ == "__main__":
    main()
