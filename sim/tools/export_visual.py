#!/usr/bin/env python3
"""Export the FW-1 visual model (AC3D, metres) for FlightGear.

Run headless:  tools/freecadcmd sim/tools/export_visual.py

Coordinate transform (documented in sim/README.md):
  CAD body axes are FlightGear model axes: x aft, y right, z up, origin at
  the wing root leading edge on the symmetry plane, units mm.  AC3D files,
  however, are Y-up: FlightGear's loader maps AC3D (x, y, z) to its model
  frame (x, -z, y).  The vertices are therefore written as
  (x_cad, z_cad, -y_cad) after the mm -> m scale, so the loaded model keeps
  x aft / y right / z up.  The CG shift is applied in
  sim/FW1/Models/FW1.xml with <offsets><x-m>-x_cg</x-m></offsets>.

The REF group (electronics, pins, PROP_DISC, ...) is excluded.  The prop is
generated here as a simple 2-blade prop of the params diameter at x_prop.
"""
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CAD_DIR = os.path.join(ROOT, "cad")
OUT_DIR = os.path.join(ROOT, "sim", "FW1", "Models")
sys.path.insert(0, CAD_DIR)

import FreeCAD                                                   # noqa: E402
import fw1_lib as L                                              # noqa: E402

TOL_MM = 0.8

BODY_PARTS = [
    "CENTER_L", "CENTER_R",
    "WING_L_S1", "WING_L_S2", "WING_L_S3",
    "WING_R_S1", "WING_R_S2", "WING_R_S3",
    "FIN_L", "FIN_R",
    "POD_F", "POD_R", "HATCH_F", "HATCH_R",
    "MOTOR_MOUNT", "MOTOR_PLATE", "SPAR_JOINER",
]
ELEVON_L = ["ELEVON_L_1", "ELEVON_L_2", "ELEVON_L_3"]
ELEVON_R = ["ELEVON_R_1", "ELEVON_R_2", "ELEVON_R_3"]


class Mesh(object):
    def __init__(self, name, material):
        self.name = name
        self.material = material
        self.verts = []
        self.tris = []

    def add_shape(self, shape):
        points, facets = shape.tessellate(TOL_MM)
        base = len(self.verts)
        pl = shape.Placement
        for p in points:
            q = pl.multVec(p)
            self.verts.append((q.x / 1000.0, q.y / 1000.0, q.z / 1000.0))
        for facet in facets:
            idx = [base + int(i) for i in facet]
            for k in range(1, len(idx) - 1):
                self.tris.append((idx[0], idx[k], idx[k + 1]))

    def add_quad(self, a, b, c, d):
        base = len(self.verts)
        self.verts.extend([a, b, c, d])
        self.tris.append((base, base + 1, base + 2))
        self.tris.append((base, base + 2, base + 3))
        # second winding so the blade/hub is never backface-culled
        self.tris.append((base, base + 2, base + 1))
        self.tris.append((base, base + 3, base + 2))

    def add_tri(self, a, b, c):
        base = len(self.verts)
        self.verts.extend([a, b, c])
        self.tris.append((base, base + 1, base + 2))
        self.tris.append((base, base + 2, base + 1))


def build_prop(mesh, x_prop_m, r_tip_m, pitch_deg):
    """Two-blade pusher prop: lofted twisted blades + hub + spinner."""
    beta = math.radians(pitch_deg)
    stations = [0.012, 0.030, 0.060, 0.090, 0.105, r_tip_m]
    r0, r1 = stations[0], stations[-1]

    for sign in (1.0, -1.0):
        rings = []
        for r in stations:
            fr = (r - r0) / (r1 - r0)
            chord = 0.024 - 0.016 * fr                  # 24 -> 8 mm
            thick = 0.0030 - 0.0018 * fr                # 3.0 -> 1.2 mm
            cy, cx = math.cos(beta), math.sin(beta)
            chord_dir = (sign * cx, cy, 0.0)            # twisted about radial axis
            thick_dir = (-cy, sign * cx, 0.0)
            center = (x_prop_m, 0.0, sign * r)
            ring = []
            for sc, st in ((1, 1), (1, -1), (-1, -1), (-1, 1)):
                ring.append((center[0] + sc * 0.5 * chord * chord_dir[0]
                             + st * 0.5 * thick * thick_dir[0],
                             center[1] + sc * 0.5 * chord * chord_dir[1]
                             + st * 0.5 * thick * thick_dir[1],
                             center[2]))
            rings.append(ring)
        for i in range(len(rings) - 1):
            a, b = rings[i], rings[i + 1]
            for k in range(4):
                mesh.add_quad(a[k], a[(k + 1) % 4],
                              b[(k + 1) % 4], b[k])
        mesh.add_quad(rings[0][0], rings[0][1], rings[0][2], rings[0][3])
        mesh.add_quad(rings[-1][0], rings[-1][1], rings[-1][2], rings[-1][3])

    # hub: cylinder along x, 293..317 mm (motor face is at 293)
    n = 16
    r_hub = 0.012
    x0, x1 = x_prop_m - 0.012, x_prop_m + 0.012
    for i in range(n):
        a0 = 2.0 * math.pi * i / n
        a1 = 2.0 * math.pi * (i + 1) / n
        p0 = (x0, r_hub * math.cos(a0), r_hub * math.sin(a0))
        p1 = (x0, r_hub * math.cos(a1), r_hub * math.sin(a1))
        p2 = (x1, r_hub * math.cos(a1), r_hub * math.sin(a1))
        p3 = (x1, r_hub * math.cos(a0), r_hub * math.sin(a0))
        mesh.add_quad(p0, p1, p2, p3)
        mesh.add_tri((x0, 0.0, 0.0), p0, p1)
        mesh.add_tri((x1, 0.0, 0.0), p3, p2)
    # aft-pointing spinner cone
    xc = x1 + 0.014
    for i in range(n):
        a0 = 2.0 * math.pi * i / n
        a1 = 2.0 * math.pi * (i + 1) / n
        p0 = (x1, r_hub * math.cos(a0), r_hub * math.sin(a0))
        p1 = (x1, r_hub * math.cos(a1), r_hub * math.sin(a1))
        mesh.add_tri((xc, 0.0, 0.0), p0, p1)


def write_ac3d(path, meshes, materials):
    with open(path, "w", encoding="ascii") as fh:
        fh.write("AC3Db\n")
        for name, rgb in materials:
            fh.write('MATERIAL "%s" rgb %.3f %.3f %.3f  amb 0.2 0.2 0.2  '
                     'emis 0 0 0  spec 0.3 0.3 0.3  shi 16  trans 0\n'
                     % (name, rgb[0], rgb[1], rgb[2]))
        fh.write("OBJECT world\nkids %d\n" % len(meshes))
        for mesh in meshes:
            fh.write("OBJECT poly\n")
            fh.write('name "%s"\n' % mesh.name)
            fh.write("numvert %d\n" % len(mesh.verts))
            for x, y, z in mesh.verts:
                # AC3D is Y-up; FlightGear maps AC3D (x, y, z) to model
                # (x, -z, y).  Write (x, z, -y) so the model loads with
                # x aft, y right, z up.
                fh.write("%.5f %.5f %.5f\n" % (x, z, -y))
            fh.write("numsurf %d\n" % len(mesh.tris))
            for tri in mesh.tris:
                fh.write("SURF 0x20\nmat %d\nrefs 3\n" % mesh.material)
                fh.write("%d 0.0 0.0\n%d 0.0 0.0\n%d 0.0 0.0\n" % tri)
            fh.write("kids 0\n")


def main():
    params = L.load_params()
    wing = L.Wing(params)
    geo, cad = params["geometry"], params["cad"]

    doc = FreeCAD.openDocument(os.path.join(CAD_DIR, "FW1.FCStd"))
    body = Mesh("BODY", 0)
    ev_l = Mesh("ELEVON_L", 1)
    ev_r = Mesh("ELEVON_R", 1)
    for name in BODY_PARTS:
        body.add_shape(doc.getObject(name).Shape)
    for name in ELEVON_L:
        ev_l.add_shape(doc.getObject(name).Shape)
    for name in ELEVON_R:
        ev_r.add_shape(doc.getObject(name).Shape)

    prop = Mesh("PROP", 2)
    build_prop(prop, float(cad["x_prop_mm"]) / 1000.0,
               0.5 * float(cad["prop_dia_mm"]) / 1000.0, 20.0)

    # elevon hinge line on the upper surface at x/c 0.75 (same points as CAD)
    ev_y0 = float(geo["elevon_y_start_frac"]) * wing.semispan
    ev_y1 = float(geo["elevon_y_end_frac"]) * wing.semispan
    hinge_frac = 1.0 - float(geo["elevon_chord_frac"])
    hp0 = wing.surface_point(ev_y0, hinge_frac, +1)
    hp1 = wing.surface_point(ev_y1, hinge_frac, +1)
    hpl0 = wing.surface_point(-ev_y0, hinge_frac, +1)
    hpl1 = wing.surface_point(-ev_y1, hinge_frac, +1)

    os.makedirs(OUT_DIR, exist_ok=True)
    out = os.path.join(OUT_DIR, "FW1.ac")
    materials = [("FW1_body_lw_pla", (0.86, 0.84, 0.79)),
                 ("FW1_elevon_lw_pla", (0.92, 0.45, 0.12)),
                 ("FW1_prop_black", (0.12, 0.12, 0.12))]
    write_ac3d(out, [body, ev_l, ev_r, prop], materials)

    print("wrote %s" % out)
    for mesh in (body, ev_l, ev_r, prop):
        print("  %-8s %6d verts %6d tris" %
              (mesh.name, len(mesh.verts), len(mesh.tris)))
    total = sum(len(m.tris) for m in (body, ev_l, ev_r, prop))
    print("total triangles: %d" % total)
    print("CG offset for Models/FW1.xml: x-m = %.4f (x_cg_target_mm=%.1f)"
          % (-float(cad["x_cg_target_mm"]) / 1000.0,
             float(cad["x_cg_target_mm"])))
    print("hinge R p0 %.6f %.6f %.6f -> p1 %.6f %.6f %.6f" %
          (hp0.x / 1000, hp0.y / 1000, hp0.z / 1000,
           hp1.x / 1000, hp1.y / 1000, hp1.z / 1000))
    print("hinge L p1 %.6f %.6f %.6f -> p0 %.6f %.6f %.6f  (axis +y)" %
          (hpl1.x / 1000, hpl1.y / 1000, hpl1.z / 1000,
           hpl0.x / 1000, hpl0.y / 1000, hpl0.z / 1000))


if __name__ == "__main__":
    main()


if __name__ == "__main__":
    main()
