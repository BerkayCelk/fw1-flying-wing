#!/usr/bin/env python3
"""FW-1 Phase F export: print-oriented STEP/STL per printed part + assembly.

Headless (FreeCAD 1.1.4):  tools/freecadcmd cad/fw1_export.py

Reads cad/FW1.FCStd and writes
  export/step/<NAME>.step   printed parts, placed in their print orientation
  export/stl/<NAME>.stl     same placement, LinearDeflection 0.05,
                            AngularDeflection 0.2, Relative False
  export/step/FW1_assembly.step  all printed + REF bodies in flight position
  export/PRINT_TABLE.md     part, material, orientation, fit bbox, mass, qty

Print placement follows the validation fit check (fw1_lib.fit_print_orientation):
  - WING_/CENTER_/ELEVON_ parts stand on the inboard face (span along +Z,
    the y face closest to the symmetry plane), footprint = (x, z), then the
    chosen rotation about the print Z;
  - other parts are flat as modelled (z up), rotated about Z.
The part is then translated so its minimum corner is at the origin.
"""
import os
import sys

import FreeCAD
import MeshPart
import Part

CAD_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(CAD_DIR)
if CAD_DIR not in sys.path:
    sys.path.insert(0, CAD_DIR)

import fw1_lib as L  # noqa: E402

DOC_PATH = os.path.join(CAD_DIR, "FW1.FCStd")
OUT_DIR = os.path.join(PROJECT, "export")
STEP_DIR = os.path.join(OUT_DIR, "step")
STL_DIR = os.path.join(OUT_DIR, "stl")
TABLE_PATH = os.path.join(OUT_DIR, "PRINT_TABLE.md")

WING_PREFIXES = ("WING_", "CENTER_", "ELEVON_")
LINEAR_DEFLECTION = 0.05
ANGULAR_DEFLECTION = 0.2


def print_mode(name):
    """Same mode split as cad/fw1_validate.py."""
    return "wing" if name.startswith(WING_PREFIXES) else "flat"


def print_placement(shape, mode, angle_deg):
    """Rotate/translate a part into the print orientation the fit chose.

    wing : model y -> print Z (inboard face down); footprint (x, z) for a
           left-hand part and (x, -z) for a right-hand part, so the fit
           angle is applied as found on the left and negated on the right.
    flat : z stays up; footprint (x, y); fit angle as found.
    """
    s = shape.copy()
    if mode == "wing":
        if s.BoundBox.YMax <= 1e-9:            # left half (y <= 0)
            s.rotate(FreeCAD.Vector(0, 0, 0), FreeCAD.Vector(1, 0, 0), -90.0)
            rot = angle_deg
        else:                                   # right half (y >= 0)
            s.rotate(FreeCAD.Vector(0, 0, 0), FreeCAD.Vector(1, 0, 0), 90.0)
            rot = -angle_deg
    else:
        rot = angle_deg
    s.rotate(FreeCAD.Vector(0, 0, 0), FreeCAD.Vector(0, 0, 1), rot)
    b = s.BoundBox
    s.translate(FreeCAD.Vector(-b.XMin, -b.YMin, -b.ZMin))
    return s


def tess_bbox(shape, deflection=0.2):
    pts, _f = shape.tessellate(deflection)
    xs = [p.x for p in pts]
    ys = [p.y for p in pts]
    zs = [p.z for p in pts]
    return (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))


def load_parts():
    doc = FreeCAD.openDocument(DOC_PATH)
    doc.recompute()
    ref_group = doc.getObject("REF")
    ref_names = [o.Name for o in ref_group.Group] if ref_group else []
    parts = {}
    for obj in doc.Objects:
        if obj.TypeId != "Part::Feature":
            continue
        parts[obj.Name] = obj
    printed = sorted(n for n in parts if n not in ref_names)
    refs = sorted(n for n in ref_names if n in parts)
    return parts, printed, refs


def main():
    os.makedirs(STEP_DIR, exist_ok=True)
    os.makedirs(STL_DIR, exist_ok=True)
    params = L.load_params()
    env = params["cad"]["envelope_mm"]
    parts, printed, refs = load_parts()

    rows = []
    mesh_issues = []
    n_step = n_stl = 0
    placement_bad = []
    for name in printed:
        shape = parts[name].Shape
        mode = print_mode(name)
        fit = L.fit_print_orientation(shape, env, mode=mode)
        placed = print_placement(shape, mode, fit["angle_deg"])
        got = tess_bbox(placed)
        want = tuple(fit["bbox_mm"])
        if any(abs(a - b) > 0.3 for a, b in zip(got, want)):
            placement_bad.append((name, got, want))

        step_path = os.path.join(STEP_DIR, name + ".step")
        put = placed.copy()
        put.exportStep(step_path)
        n_step += 1

        mesh = MeshPart.meshFromShape(
            Shape=put, LinearDeflection=LINEAR_DEFLECTION,
            AngularDeflection=ANGULAR_DEFLECTION, Relative=False)
        stl_path = os.path.join(STL_DIR, name + ".stl")
        mesh.write(stl_path)
        n_stl += 1
        nonman = mesh.hasNonManifolds()
        solid = mesh.isSolid()
        if nonman or not solid:
            mesh_issues.append((name, solid, nonman))

        mat_key, material = L.material_key_for(name, params)
        mass = L.print_mass_g(shape, material, params)
        rows.append({
            "name": name, "material": material, "mode": mode,
            "angle": fit["angle_deg"],
            "bbox": fit["bbox_mm"], "mass": mass, "facets": mesh.CountFacets,
            "solid": solid, "nonmanifold": nonman,
        })

    # assembly: everything in flight position
    asm = Part.makeCompound([parts[n].Shape for n in printed + refs])
    asm_path = os.path.join(STEP_DIR, "FW1_assembly.step")
    asm.exportStep(asm_path)

    # print table
    lines = []
    lines.append("# FW-1 print table")
    lines.append("")
    lines.append("Generated by `cad/fw1_export.py` from `cad/FW1.FCStd` "
                 "(FreeCAD 1.1.4, headless).")
    lines.append("")
    lines.append("- Envelope: %.0f x %.0f x %.0f mm" %
                 (float(env[0]), float(env[1]), float(env[2])))
    lines.append("- Print orientation: WING_/CENTER_/ELEVON_ parts stand on "
                 "the inboard face (span +Z); other parts flat (z up).")
    lines.append("- Orientation angle is the rotation about the print Z "
                 "chosen by the validation fit check.")
    lines.append("- Mass estimate: spec 8.7 (A * t_wall_eff * rho + V * "
                 "infill * rho).")
    lines.append("")
    lines.append("| Part | Material | Orientation | Fit bbox mm | Mass g | "
                 "STL facets | Mesh | Qty |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for r in rows:
        mesh_txt = "ok" if (r["solid"] and not r["nonmanifold"]) else "FAIL"
        lines.append("| %s | %s | %s @%g deg | %.1f x %.1f x %.1f | "
                     "%.2f | %d | %s | 1 |" % (
                         r["name"], r["material"], r["mode"], r["angle"],
                         r["bbox"][0], r["bbox"][1], r["bbox"][2],
                         r["mass"], r["facets"], mesh_txt))
    total = sum(r["mass"] for r in rows)
    lines.append("")
    lines.append("Printed parts: %d; total estimated mass %.2f g." %
                 (len(rows), total))
    lines.append("")
    lines.append("Files: `export/step/<NAME>.step`, `export/stl/<NAME>.stl` "
                 "(%d each); assembly `export/step/FW1_assembly.step` "
                 "(printed + REF, flight position)." % len(rows))
    if mesh_issues:
        lines.append("")
        lines.append("Mesh issues:")
        for name, solid, nonman in mesh_issues:
            lines.append("- %s: isSolid=%s hasNonManifolds=%s" %
                         (name, solid, nonman))
    with open(TABLE_PATH, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    # console summary
    print("exported %d STEP parts, %d STL parts, assembly %s" % (
        n_step, n_stl, os.path.basename(asm_path)), flush=True)
    print("print table: %s (%d printed parts, %.2f g)" % (
        TABLE_PATH, len(rows), total), flush=True)
    for r in rows:
        print("  %-12s %-10s %-4s @%3g  %6.1f x %6.1f x %6.1f  %6.2f g  "
              "%6d facets  %s" % (
                  r["name"], r["material"], r["mode"], r["angle"],
                  r["bbox"][0], r["bbox"][1], r["bbox"][2], r["mass"],
                  r["facets"],
                  "ok" if (r["solid"] and not r["nonmanifold"]) else "FAIL"),
              flush=True)
    for name, got, want in placement_bad:
        print("PLACEMENT MISMATCH %s: got %.1fx%.1fx%.1f, fit %.1fx%.1fx"
              "%.1f" % (name, got[0], got[1], got[2],
                        want[0], want[1], want[2]), flush=True)
    if mesh_issues:
        print("MESH ISSUES: %d" % len(mesh_issues), flush=True)
        for name, solid, nonman in mesh_issues:
            print("  %s isSolid=%s hasNonManifolds=%s" %
                  (name, solid, nonman), flush=True)
    else:
        print("mesh check: all STL solids, no non-manifold edges", flush=True)
    if placement_bad:
        print("placement check: %d mismatch(es)" % len(placement_bad),
              flush=True)
    else:
        print("placement check: all parts match the fit bbox", flush=True)


main()
