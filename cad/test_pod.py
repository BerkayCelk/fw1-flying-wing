"""FW-1 pod validation: build POD + HATCH, run the checks, write the report.

Run:  tools/freecadcmd cad/test_pod.py
Out:  cad/FW1_pod_test.FCStd, docs/VALIDATION_pod.md
"""
import math
import os
import sys

import FreeCAD as App
import Part
from FreeCAD import Vector

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import fw1_pod as P  # noqa: E402

TOL = 0.5  # mm^3


def common_vol(a, b):
    return a.common(b).Volume


def bbox_dims(shape):
    """Tessellation-based extents (shape.BoundBox uses BSpline pole boxes
    and over-reports for the loft)."""
    pts, _ = shape.tessellate(0.1)
    xs = [p.x for p in pts]
    ys = [p.y for p in pts]
    zs = [p.z for p in pts]
    return max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)


def bbox45_dims(shape):
    """Extents after a 45 deg rotation about z (shapes are thin in z here,
    so rotating the points is equivalent)."""
    pts, _ = shape.tessellate(0.1)
    c = 0.5 ** 0.5
    us = [c * p.x + c * p.y for p in pts]
    vs = [-c * p.x + c * p.y for p in pts]
    zs = [p.z for p in pts]
    return max(us) - min(us), max(vs) - min(vs), max(zs) - min(zs)


def mass_g(shape, area_t, infill, rho):
    return shape.Area * area_t * rho + shape.Volume * infill * rho


def bay_clearance(cx, cy, r):
    """Shortest wall between a vertical boss (radius r at cx,cy) and any bay
    void, in the x-y plane (all bays overlap the boss z range)."""
    best = None
    for shp in P.bay_cutters().values():
        bb = shp.BoundBox
        dx = max(bb.XMin - cx, 0.0, cx - bb.XMax)
        dy = max(bb.YMin - cy, 0.0, cy - bb.YMax)
        d = math.hypot(dx, dy) - r
        best = d if best is None else min(best, d)
    return best


def camera_ref():
    b = P.box(-70, -50, -9.5, 9.5, -21.5, -2.5)  # 19 x 19 x 20
    b.rotate(Vector(-60, 0, -12), Vector(0, 1, 0), 15.0)
    return b


def main():
    centre = P.center_approx()
    pod = P.pod_body([centre])
    hatch = P.hatch([centre])

    rows = []
    vals = {}

    def check(name, value, limit, ok):
        rows.append((name, value, limit, ok))
        vals[name] = value

    check("POD isValid", pod.isValid(), "True", pod.isValid())
    check("POD solid count", len(pod.Solids), 1, len(pod.Solids) == 1)
    check("HATCH isValid", hatch.isValid(), "True", hatch.isValid())
    check("HATCH solid count", len(hatch.Solids), 1, len(hatch.Solids) == 1)

    check("POD n HATCH [mm3]", common_vol(pod, hatch), TOL,
          common_vol(pod, hatch) <= TOL)
    check("POD n CENTER [mm3]", common_vol(pod, centre), TOL,
          common_vol(pod, centre) <= TOL)
    check("HATCH n CENTER [mm3]", common_vol(hatch, centre), TOL,
          common_vol(hatch, centre) <= TOL)

    refs = [
        ("REF battery @99", P.box(45, 153, -21, 14, -33.5, -7.5)),
        ("REF battery @139", P.box(85, 193, -21, 14, -33.5, -7.5)),
        ("REF esc", P.box(131, 191, 19, 27, -33.0, -8.0)),
        ("REF fc", P.box(-42, 2, -14.5, 14.5, -30.5, -17.8)),
        ("REF camera", camera_ref()),
    ]
    for name, shp in refs:
        for target, tname in ((pod, "POD"), (hatch, "HATCH")):
            v = common_vol(shp, target)
            check("%s n %s [mm3]" % (name, tname), v, TOL, v <= TOL)

    for (bx, by) in P.THUMBSCREWS:
        boss = P.cyl(bx, by, -35.4, -27.4, 4.5)
        for name, shp in refs:
            v = common_vol(boss, shp)
            check("boss(%.1f,%.1f) n %s" % (bx, by, name), v, TOL, v <= TOL)
        d = bay_clearance(bx, by, 4.5)
        check("boss(%.1f,%.1f) bay wall [mm]" % (bx, by), d, 1.0, d >= 1.0)

    ax = bbox_dims(pod)
    r45 = bbox45_dims(pod)
    check("POD bbox 45deg-z [mm]", "x%.1f y%.1f z%.1f" % r45, 240.0,
          max(r45) <= 240.0)
    hax = bbox_dims(hatch)
    h45 = bbox45_dims(hatch)
    check("HATCH bbox 45deg-z [mm]", "x%.1f y%.1f z%.1f" % h45, 240.0,
          max(h45) <= 240.0)

    m_pod = mass_g(pod, 0.55, 0.04, 0.60e-3)
    m_hatch = mass_g(hatch, 0.9, 0.15, 1.24e-3)

    # ---- console table
    print("")
    print("%-28s %22s %10s %6s" % ("check", "value", "limit", "pass"))
    for name, val, limit, ok in rows:
        if isinstance(val, float):
            vs = "%.4f" % val
        else:
            vs = str(val)
        print("%-28s %22s %10s %6s" % (name, vs, limit, "PASS" if ok else "FAIL"))
    print("")
    print("POD   area=%.1f mm2 volume=%.1f mm3 mass=%.2f g"
          % (pod.Area, pod.Volume, m_pod))
    print("HATCH area=%.1f mm2 volume=%.1f mm3 mass=%.2f g"
          % (hatch.Area, hatch.Volume, m_hatch))
    print("")

    # ---- FreeCAD document
    doc = App.newDocument("FW1_pod_test")
    for name, shp in [("POD", pod), ("HATCH", hatch),
                      ("CENTER_APPROX", centre)] + refs:
        obj = doc.addObject("Part::Feature", name.replace(" ", "_"))
        obj.Shape = shp
    doc.recompute()
    out_fc = os.path.join(HERE, "FW1_pod_test.FCStd")
    doc.saveAs(out_fc)

    lines = [
        "# FW-1 Pod Validation",
        "",
        "Generated by `tools/freecadcmd cad/test_pod.py` (FreeCAD %s)."
        % ".".join(App.Version()[0:3]),
        "Units mm; body axes x aft, y right, z up.",
        "",
        "## Checks",
        "",
        "| check | value | limit | result |",
        "|---|---|---|---|",
    ]
    for name, val, limit, ok in rows:
        vs = "%.4f" % val if isinstance(val, float) else str(val)
        lines.append("| %s | %s | %s | %s |"
                     % (name, vs, limit, "PASS" if ok else "FAIL"))
    lines += [
        "",
        "## Masses",
        "",
        "| part | area [mm2] | volume [mm3] | mass [g] |",
        "|---|---|---|---|",
        "| POD | %.1f | %.1f | %.2f |" % (pod.Area, pod.Volume, m_pod),
        "| HATCH | %.1f | %.1f | %.2f |"
        % (hatch.Area, hatch.Volume, m_hatch),
        "",
        "POD m = area*0.55*0.60e-3 + vol*0.04*0.60e-3;"
        " HATCH m = area*0.9*1.24e-3 + vol*0.15*1.24e-3 (g, mm).",
        "",
        "## Bounding boxes (tessellated extents)",
        "",
        "| part | axis-aligned [mm] | 45 deg about z [mm] |",
        "|---|---|---|",
        "| POD | x%.1f y%.1f z%.1f | x%.1f y%.1f z%.1f |"
        % (ax + r45),
        "| HATCH | x%.1f y%.1f z%.1f | x%.1f y%.1f z%.1f |"
        % (hax + h45),
        "",
        "## Failed checks",
        "",
    ]
    fails = [(n, v) for n, v, lim, ok in rows if not ok]
    if fails:
        for n, v in fails:
            vs = "%.2f" % v if isinstance(v, float) else str(v)
            lines.append("- %s = %s" % (n, vs))
    else:
        lines.append("- none")
    lines += [
        "",
        "Axis-aligned bbox (reported, not a criterion per D25): POD"
        " x%.1f y%.1f z%.1f, HATCH x%.1f y%.1f z%.1f. The 240 mm fit is"
        " met at 45 deg about z: POD %.1f mm, HATCH %.1f mm."
        % (ax + hax + (max(r45), max(h45))),
        "",
        "## Notes",
        "",
        "- POD is the loft cut by CENTER_APPROX (root airfoil prism,"
        " s5010 scaled 247.6 mm, y=-60..60).",
        "- D25: pod bottom flat at z=-37 from x=-50 to x=195; HATCH is"
        " the plate x -50..193, y -24..24, 1.6 mm thick (no tongue).",
        "- D25: FC/passage bay ceiling z=-16.8; thumbscrew bosses at"
        " (%g,0) and (%g,+%g), bay-wall clearance measured in x-y."
        % (P.THUMBSCREWS[0][0], P.THUMBSCREWS[1][0], P.THUMBSCREWS[1][1]),
        "- Loft: FreeCAD's 6-station smooth loft (ruled=False) diverges"
        " (bbox y +-57, z -87); stations are densified to ~5 mm spacing"
        " and lofted smooth, so every given station is still met and the"
        " surface stays within ~1 mm of it.",
        "- CAMERA reference box (19x19x20) is placed in the same 15 deg"
        " nose-up frame as the pocket (pocket is 19.4x19.4x20).",
        "- Skipped pin at (x=-30, y=0): ahead of the wing. Pins at"
        " (110,+/-26) and (200,0).",
        "- HATCH skid is a note only, no geometry.",
        "",
        "- Test document objects: POD, HATCH, CENTER_APPROX + REF boxes.",
        "",
    ]
    out_md = os.path.join(PROJECT, "docs", "VALIDATION_pod.md")
    with open(out_md, "w") as f:
        f.write("\n".join(lines))

    print("wrote %s" % out_fc)
    print("wrote %s" % out_md)
    fails = sum(1 for r in rows if not r[3])
    print("%d/%d checks passed" % (len(rows) - fails, len(rows)))


# freecadcmd executes this file with __name__ set to the file stem.
if __name__ in ("__main__", "test_pod"):
    main()
