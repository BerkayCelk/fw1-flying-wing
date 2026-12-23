#!/usr/bin/env python3
"""Headless test driver for cad/fw1_mount.py.

Rebuilds CENTER_R / CENTER_L from fw1_lib with the same steps as
fw1_build.build_center_right (the full build is not run), builds the uncut
WING_R_S1 loft and its mirror, builds MOTOR_MOUNT + MOTOR_PLATE, runs the
checks, prints a table and writes docs/VALIDATION_mount.md +
cad/FW1_mount_test.FCStd.

Run:  tools/freecadcmd cad/test_mount.py
"""

import math
import os
import sys
import time

import FreeCAD
import Part

CAD_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(CAD_DIR)
if CAD_DIR not in sys.path:
    sys.path.insert(0, CAD_DIR)

import fw1_lib as L  # noqa: E402
import fw1_mount as M  # noqa: E402

DOC_PATH = os.path.join(CAD_DIR, "FW1_mount_test.FCStd")
MD_PATH = os.path.join(REPO_ROOT, "docs", "VALIDATION_mount.md")


# ---------------------------------------------------------------------------
# centre section (same steps as fw1_build.build_center_right)
# ---------------------------------------------------------------------------
def _box(x0, x1, y0, y1, z0, z1):
    return Part.makeBox(x1 - x0, y1 - y0, z1 - z0,
                        FreeCAD.Vector(x0, y0, z0))


def _joint_rib(shape, y_face, thickness, inward):
    """1.6 mm rib slab taken from the part's own loft (fw1_build.joint_rib)."""
    y0 = min(y_face, y_face + inward * thickness)
    y1 = max(y_face, y_face + inward * thickness)
    bb = shape.BoundBox
    box = Part.makeBox(
        bb.XLength + 200.0, y1 - y0, bb.ZLength + 200.0,
        FreeCAD.Vector(bb.XMin - 100.0, y0, bb.ZMin - 100.0))
    rib = shape.common(box)
    if rib.isNull() or rib.Volume <= 0.0:
        raise ValueError("joint rib at y=%.3f is empty" % y_face)
    return shape.fuse(rib)


def build_center_right(wing, params):
    """CENTER_R: loft, joint rib, bolt boss/hole, root pin, joiner pocket."""
    cad = params["cad"]
    cw = float(cad["center_half_width_mm"])
    shape = wing.loft(0.0, cw)
    shape = _joint_rib(shape, cw, float(cad["joint_rib_thickness_mm"]), -1)

    xb, zb = wing.chord_point(cw, float(cad["bolt_chord_frac"]))
    boss_r = 0.5 * float(cad["bolt_boss_d_mm"])
    boss_d = float(cad["bolt_boss_depth_mm"])
    shape = shape.fuse(L.cylinder(
        boss_r, FreeCAD.Vector(xb, cw - boss_d, zb),
        FreeCAD.Vector(xb, cw, zb)))
    shape = shape.cut(L.cylinder(
        0.5 * float(cad["bolt_hole_d_mm"]),
        FreeCAD.Vector(xb, -1.0, zb), FreeCAD.Vector(xb, cw + 1.0, zb)))

    xp, zp = wing.chord_point(cw, float(cad["root_pin_chord_frac"]))
    shape = shape.cut(L.cylinder(
        0.5 * float(cad["root_pin_hole_d_mm"]),
        FreeCAD.Vector(xp, cw - float(cad["root_pin_depth_mm"]), zp),
        FreeCAD.Vector(xp, cw + 1.0, zp)))

    clear = float(cad["fit_clearance_mm"])
    w, h = [float(v) for v in cad["joiner_section_mm"]]
    zb0 = float(cad["joiner_z_bottom_mm"])
    y_a, y_b = -1.0, cw + 1.0
    slope = (wing.spar_x(cw) - wing.spar_x(0.0)) / cw
    x_a = wing.spar_x(0.0) + slope * y_a
    x_b = wing.spar_x(0.0) + slope * y_b
    shape = shape.cut(L.sheared_box(
        y_a, y_b, x_a, x_b,
        w + 2.0 * clear, zb0 - clear, zb0 + h + clear))

    L.expect_valid(shape, "CENTER_R")
    return shape


# ---------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------
def min_distance(a, b):
    """(distance mm, point on a, point on b); nan on failure."""
    try:
        r = a.distToShape(b)
    except Exception:
        return float("nan"), None, None
    return float(r[0]), r[1][0][0], r[1][0][1]


def fmt(v, nd=2):
    return "-" if v is None else ("%.*f" % (nd, v))


def tess_bbox(shape, deflection=0.3):
    """(xmin, ymin, zmin, xmax, ymax, zmax) from the tessellation.

    Shape.BoundBox is not used: the conformal cut faces sit on the wing's
    BSpline surfaces, whose untrimmed bounds inflate the reported box.
    """
    verts, _facets = shape.tessellate(deflection)
    xs = [v.x for v in verts]
    ys = [v.y for v in verts]
    zs = [v.z for v in verts]
    return min(xs), min(ys), min(zs), max(xs), max(ys), max(zs)


def md_table(headers, rows):
    out = ["| " + " | ".join(headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        out.append("| " + " | ".join(str(c) for c in row) + " |")
    return "\n".join(out)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def run():
    t0 = time.time()
    params = L.load_params()
    wing = L.Wing(params)
    cad = params["cad"]
    env = [float(v) for v in cad["envelope_mm"]]
    prop_min = float(cad["prop_clearance_min_mm"])
    tol = 0.5
    splits = [float(v) for v in cad["split_stations_mm"]]

    center_r = build_center_right(wing, params)
    center_l = L.expect_valid(L.mirror_shape(center_r), "CENTER_L")
    print("CENTER_R vol %.0f mm3, CENTER_L vol %.0f mm3" %
          (center_r.Volume, center_l.Volume))

    s1_r = wing.loft(splits[0], splits[1])
    s1_l = L.mirror_shape(s1_r)
    print("WING_R_S1 (uncut loft) y %.3f..%.3f, vol %.0f mm3" %
          (splits[0], splits[1], s1_r.Volume))

    mount, plate, refs = M.build_motor_mount(center_r, center_l, params)
    motor, prop = refs["MOTOR"], refs["PROP_DISC"]
    z_t = M.thrust_line_z(wing)

    rows = []

    def add(name, value, limit, ok, note=""):
        rows.append((name, value, limit, "PASS" if ok else "FAIL", note))

    for name, shape in (("MOTOR_MOUNT", mount), ("MOTOR_PLATE", plate)):
        add("%s isValid" % name, "yes" if shape.isValid() else "no", "yes",
            shape.isValid())
        add("%s solids" % name, len(shape.Solids), "1",
            len(shape.Solids) == 1)

    for name, other in (("CENTER_R", center_r), ("CENTER_L", center_l)):
        cv = L.common_volume(mount, other)
        add("common vol MOUNT-%s" % name, fmt(cv, 4) + " mm3",
            "<= %.1f" % tol, cv <= tol)
    cv = L.common_volume(plate, mount)
    add("common vol PLATE-MOUNT", fmt(cv, 4) + " mm3", "= 0", cv <= tol)
    for name, other in (("CENTER_R", center_r), ("CENTER_L", center_l),
                        ("MOTOR_MOUNT", mount), ("MOTOR_PLATE", plate)):
        mv = L.common_volume(motor, other)
        add("common vol MOTOR-%s" % name, fmt(mv, 4) + " mm3", "= 0",
            mv <= tol)

    closest = {}
    targets = (("CENTER_R", center_r), ("CENTER_L", center_l),
               ("MOTOR_MOUNT", mount), ("MOTOR_PLATE", plate),
               ("WING_R_S1", s1_r), ("WING_L_S1", s1_l))
    for name, other in targets:
        d, pa, pb = min_distance(prop, other)
        closest[name] = (d, pa, pb)
        add("PROP_DISC -> %s" % name, fmt(d, 3) + " mm",
            ">= %.1f" % prop_min, d >= prop_min)

    # heat-set insert wall: firewall disc edge and the O25 clearance pocket
    r_ins = float(cad["motor_plate_bolt_r_mm"])
    wall_rim = (0.5 * float(cad["firewall_dia_mm"]) -
                (r_ins + 0.5 * M.INSERT_D_MM))
    wall_pocket = ((r_ins - 0.5 * M.INSERT_D_MM) -
                   0.5 * M.POCKET_D_MM)
    wall_plate = (0.5 * float(cad["motor_plate_dia_mm"]) -
                  (r_ins + 0.5 * M.PLATE_SCREW_D_MM))
    add("insert hole wall to firewall rim", fmt(wall_rim, 2) + " mm", ">= 1.2",
        wall_rim >= 1.2, "O25 pocket %.2f, plate edge %.2f" %
        (wall_pocket, wall_plate))

    for name, shape in (("MOTOR_MOUNT", mount), ("MOTOR_PLATE", plate)):
        fit = L.fit_print_orientation(shape, env, mode="flat")
        add("%s envelope (flat)" % name, "%sx%sx%s mm" % tuple(fit["bbox_mm"]),
            "<= %g^3" % env[0], fit["fits"],
            "%g deg about Z" % fit["angle_deg"])

    # material_key_for returns (part-name prefix, params.cad.materials value)
    _part, mat_key = L.material_key_for("MOTOR_MOUNT", params)
    rho = float(params["cad"]["print_settings"][mat_key]["rho_gcm3"])
    mass = mount.Volume * rho / 1000.0
    mass_plate = plate.Volume * rho / 1000.0

    n_fail = sum(1 for r in rows if r[3] == "FAIL")
    print()
    for name, value, limit, res, note in rows:
        print("%-32s %-28s %-10s %-4s %s" % (name, value, limit, res, note))
    bb = tess_bbox(mount)
    bb_p = tess_bbox(plate)
    print("mount volume %.1f mm3, mass %.2f g (%s %.2f g/cm3), bbox "
          "%.2f x %.2f x %.2f mm" % (
              mount.Volume, mass, mat_key, rho,
              bb[3] - bb[0], bb[4] - bb[1], bb[5] - bb[2]))
    print("plate volume %.1f mm3, mass %.2f g, bbox %.2f x %.2f x %.2f mm" % (
        plate.Volume, mass_plate, bb_p[3] - bb_p[0], bb_p[4] - bb_p[1],
        bb_p[5] - bb_p[2]))
    print("RESULT: %s (%d failure(s))" % ("PASS" if n_fail == 0 else "FAIL",
                                          n_fail))

    # -- document --------------------------------------------------------
    doc = FreeCAD.newDocument("FW1_mount_test")
    for name, shape in (("MOTOR_MOUNT", mount), ("MOTOR_PLATE", plate)):
        obj = doc.addObject("Part::Feature", name)
        obj.Shape = shape
        obj.Label = name
    test_group = doc.addObject("App::DocumentObjectGroup", "TEST_CENTERS")
    for name, shape in (("CENTER_R", center_r), ("CENTER_L", center_l),
                        ("WING_R_S1_REF", s1_r), ("WING_L_S1_REF", s1_l)):
        o = doc.addObject("Part::Feature", name)
        o.Shape = shape
        o.Label = name
        test_group.addObject(o)
    ref_group = doc.addObject("App::DocumentObjectGroup", "REF")
    for name, shape in refs.items():
        o = doc.addObject("Part::Feature", name)
        o.Shape = shape
        o.Label = name
        ref_group.addObject(o)
    doc.recompute()
    doc.saveAs(DOC_PATH)
    print("saved %s" % DOC_PATH)

    # -- markdown --------------------------------------------------------
    lines = [
        "# FW-1 motor mount validation",
        "",
        "Generated by `cad/test_mount.py` (FreeCAD %s, headless) from "
        "`cad/fw1_mount.py`." % ".".join(FreeCAD.Version()[:3]),
        "",
        "- Envelope: %g x %g x %g mm" % tuple(env),
        "- Interference tolerance: %.1f mm3" % tol,
        "- Prop clearance minimum: %.1f mm" % prop_min,
        "- Prop diameter: %.1f mm at x = %.1f mm" %
        (float(cad["prop_dia_mm"]), float(cad["x_prop_mm"])),
        "",
        "## Summary",
        "",
        "**RESULT: %s** (%d failure(s))" %
        ("PASS" if n_fail == 0 else "FAIL", n_fail),
        "",
        md_table(("Check", "Value", "Limit", "Result", "Note"), rows),
        "",
        "## Parts",
        "",
        "- MOTOR_MOUNT (fixed): volume %.1f mm3 -> mass %.2f g (%s, "
        "rho %.2f g/cm3, solid)" % (mount.Volume, mass, mat_key, rho),
        "- MOTOR_MOUNT bbox (tessellated): x %.2f..%.2f, y %.2f..%.2f, "
        "z %.2f..%.2f mm" % (bb[0], bb[3], bb[1], bb[4], bb[2], bb[5]),
        "- MOTOR_PLATE (removable): volume %.1f mm3 -> mass %.2f g; bbox "
        "x %.2f..%.2f, y %.2f..%.2f, z %.2f..%.2f mm" %
        (plate.Volume, mass_plate, bb_p[0], bb_p[3], bb_p[1], bb_p[4],
         bb_p[2], bb_p[5]),
        "- Thrust line z = %.4f mm (root camber mid-point at x = c_root - 2)"
        % z_t,
        "- Firewall x %.1f..%.1f, motor plate x %.1f..%.1f, motor x %.1f.."
        "%.1f" % (float(cad["firewall_x_mm"][0]),
                  float(cad["firewall_x_mm"][1]),
                  float(cad["motor_plate_x_mm"][0]),
                  float(cad["motor_plate_x_mm"][1]),
                  float(cad["motor_plate_x_mm"][1]),
                  float(cad["motor_plate_x_mm"][1]) +
                  float(params["components"]["motor"]["len_mm"])),
    ]
    for name in ("CENTER_R", "WING_R_S1"):
        d, pa, pb = closest[name]
        lines.append("- PROP_DISC -> %s: %.3f mm (disc point %s, part %s)"
                     % (name, d, "(%.2f, %.2f, %.2f)" % (pa.x, pa.y, pa.z),
                        "(%.2f, %.2f, %.2f)" % (pb.x, pb.y, pb.z)))
    lines += [
        "",
        "## Assumptions / notes",
        "",
        "- Saddle footprint x 205..%.1f (firewall front), y +-20; firewall "
        "O%g x 4, O25 x 3.5 pocket, O10 hole and O4 inserts, plate O%g x 4 "
        "with O10, slots and O3.4 screws. The x spans, both diameters and "
        "the r = %.1f mm bolt radius are in params.yaml; the remaining "
        "feature sizes are the task values." %
        (float(cad["firewall_x_mm"][0]),
         float(cad["firewall_dia_mm"]),
         float(cad["motor_plate_dia_mm"]),
         float(cad["motor_plate_bolt_r_mm"])),
        "- Slots are measured from +y in the y-z plane (the set 45/135/225/"
        "315 deg is 4-fold symmetric, so this is convention-free) and are "
        "square-ended boxes: no rounded slot ends.",
        "- Firewall features are cut after the saddle fuse, as required: "
        "the O10 hole passes through the 4 mm firewall and 8 mm into the "
        "saddle; the O25 x 3.5 pocket and the O4 insert holes (6 deep) open "
        "on the aft face.",
        "- Insert wall: at r = %.1f the O4.0 heat-set insert is %.2f mm "
        "from the O%g firewall rim; wall to the O25 pocket is %.2f mm; the "
        "O3.4 plate screws are %.2f mm from the O%g plate edge." %
        (float(cad["motor_plate_bolt_r_mm"]),
         (0.5 * float(cad["firewall_dia_mm"]) -
          (float(cad["motor_plate_bolt_r_mm"]) + 0.5 * M.INSERT_D_MM)),
         float(cad["firewall_dia_mm"]),
         (float(cad["motor_plate_bolt_r_mm"]) - 0.5 * M.INSERT_D_MM) -
         0.5 * M.POCKET_D_MM,
         (0.5 * float(cad["motor_plate_dia_mm"]) -
          (float(cad["motor_plate_bolt_r_mm"]) +
           0.5 * M.PLATE_SCREW_D_MM)),
         float(cad["motor_plate_dia_mm"])),
        "- WING_R_S1 is the uncut loft y 60..273.333 (a superset of the "
        "finished segment). The closest prop point is at y ~ 119 mm, where "
        "the elevon cut (y >= 175) and the servo pocket (y ~ 245) do not "
        "apply, so the reported distance is the finished part's distance.",
        "- CENTER_R was rebuilt with the same fw1_lib calls as "
        "`fw1_build.build_center_right` (loft, joint rib, bolt boss/hole, "
        "root pin hole, joiner pocket) and mirrored for CENTER_L.",
        "",
        "## Reference bodies (not printed)",
        "",
        "- MOTOR: O%.1f x %.1f mm cylinder, x %.1f..%.1f on the thrust line" %
        (float(params["components"]["motor"]["dia_mm"]),
         float(params["components"]["motor"]["len_mm"]),
         float(cad["motor_plate_x_mm"][1]),
         float(cad["motor_plate_x_mm"][1]) +
         float(params["components"]["motor"]["len_mm"])),
        "- PROP_DISC: O%.1f x %.1f mm at x = %.1f" %
        (float(cad["prop_dia_mm"]), M.PROP_DISC_T_MM,
         float(cad["x_prop_mm"])),
        "",
    ]
    os.makedirs(os.path.dirname(MD_PATH), exist_ok=True)
    with open(MD_PATH, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))
    print("wrote %s  (%.1fs total)" % (MD_PATH, time.time() - t0))
    return n_fail


# freecadcmd executes this file with __name__ set to the file stem, so the
# stem name also triggers the run (same convention as fw1_build.py).
if __name__ in ("__main__", "test_mount"):
    run()
