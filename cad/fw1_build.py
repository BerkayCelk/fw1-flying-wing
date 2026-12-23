#!/usr/bin/env python3
"""FW-1 CAD generator -- steps 1, 2a, 2b and 3 (docs/CAD_SPEC.md).

Builds the RIGHT side only; every left part is the mirror of the finished
right part across y=0 (spec section 1):

  WING_R_S1..S3  outer-wing segments: solid loft, 1.6 mm joint ribs at split
                 faces, spar tunnel (OD+clearance), Ø3.3 joint-pin holes at
                 glued joints, root Ø4.3 pin hole + M3 heat-set insert hole,
                 elevon cut, servo pocket/tabs/lead channel in S1,
                 fin pin holes in S3
  CENTER_R       centre-section skin with joint rib, matching Ø4.3 pin hole,
                 M3 through-hole, the SPAR_JOINER pocket, the lead-channel
                 continuation, GPS pocket + pod alignment-pin holes on the
                 centre side, motor-mount saddle bolt holes and the Ø6 drop
                 from the lead-channel end through the lower skin
  SPAR_JOINER    PETG V-block, 22 x 18 legs, Ø8.3 sockets 55 deep
  ELEVON_R_1..3  aft loft pieces with 30 deg lower bevel, Ø2.3 rod tunnel,
                 horn boss at the servo station (piece 1)
  FIN_R          NACA0008 fin on the wing tip upper surface, conformal root,
                 1.6 mm root rib, 2 x Ø2.3 pin holes 10 mm deep
  POD / HATCH_F  ventral pod (fw1_pod), conformal to the finished centre
  / HATCH_R      section, with the ESC-bay ceiling opened under the lead drop
                 and the Ø8 motor-wire tunnel through the tail (D27)
  MOTOR_MOUNT    PETG saddle + firewall (fw1_mount), trimmed to the pod's
  MOTOR_PLATE    rear fairing; removable motor plate
  WING_L_* / CENTER_L / ELEVON_L_* / FIN_L   mirrors of the finished right parts
  REF            SPAR_TUBE_R/L, pins (joint, fin), ELEVON_ROD_R/L, SERVO_R/L,
                 BATTERY, ESC, FC, GPS, CAMERA, MOTOR, PROP_DISC

Run headless:  tools/freecadcmd cad/fw1_build.py
"""

import math
import os
import re
import sys
import time

import FreeCAD
import Part

CAD_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(CAD_DIR)
if CAD_DIR not in sys.path:
    sys.path.insert(0, CAD_DIR)

import fw1_lib as L  # noqa: E402
import fw1_mount as MOUNT  # noqa: E402
import fw1_pod as PODS  # noqa: E402

DOC_PATH = os.path.join(CAD_DIR, "FW1.FCStd")
PARAMS_PATH = os.path.join(REPO_ROOT, "params.yaml")


# ---------------------------------------------------------------------------
# split stations (envelope fit, spec section 7)
# ---------------------------------------------------------------------------
def _segments_fit(wing, ys, envelope):
    results = []
    for a, b in zip(ys[:-1], ys[1:]):
        shape = wing.loft(a, b)
        fit = L.fit_print_orientation(shape, envelope, mode="wing")
        results.append((a, b, fit))
    return results


def choose_split_stations(params, wing):
    """Pick the fewest, roughly equal outer-wing segments that fit.

    If cad.split_stations_mm already holds a list, it is used when every
    segment still fits; otherwise it is recomputed and rewritten.
    """
    cad = params["cad"]
    y0 = float(cad["center_half_width_mm"])
    y1 = wing.semispan
    env = cad["envelope_mm"]

    existing = cad.get("split_stations_mm")
    if isinstance(existing, (list, tuple)) and len(existing) >= 2:
        ys = [float(v) for v in existing]
        if abs(ys[0] - y0) < 1e-6 and abs(ys[-1] - y1) < 1e-6:
            checks = _segments_fit(wing, ys, env)
            if all(c[2]["fits"] for c in checks):
                print("split stations: using cad.split_stations_mm =", ys)
                for a, b, fit in checks:
                    print("  y %.2f..%.2f  fit bbox %s  angle %s" %
                          (a, b, fit["bbox_mm"], fit["angle_deg"]))
                return ys
            print("split stations: stored list no longer fits the envelope; "
                  "recomputing")

    n_min = max(1, int(math.ceil((y1 - y0) / float(env[2]))))
    chosen = None
    for n in range(n_min, n_min + 6):
        ys = [y0 + (y1 - y0) * i / n for i in range(n + 1)]
        checks = _segments_fit(wing, ys, env)
        print("split stations: trying %d equal segments" % n)
        for a, b, fit in checks:
            print("  y %.2f..%.2f  fit bbox %s  angle %s  fits=%s" %
                  (a, b, fit["bbox_mm"], fit["angle_deg"], fit["fits"]))
        if all(c[2]["fits"] for c in checks):
            chosen = ys
            break
    if chosen is None:
        raise RuntimeError("no equal split fits cad.envelope_mm")
    _write_split_stations(chosen)
    params["cad"]["split_stations_mm"] = chosen
    return chosen


def _write_split_stations(ys):
    """Write the chosen |y| list back to params.yaml (the one allowed edit)."""
    with open(PARAMS_PATH, "r", encoding="utf-8") as fh:
        text = fh.read()
    value = "[" + ", ".join("%.3f" % y for y in ys) + "]"
    pat = re.compile(r"^(\s*split_stations_mm:\s*)(.*)$", re.MULTILINE)

    def repl(m):
        rest = m.group(2)
        comment = ""
        if "#" in rest:
            comment = "   " + rest[rest.index("#"):]
        return m.group(1) + value + comment

    new_text, count = pat.subn(repl, text)
    if count != 1:
        raise RuntimeError("could not update cad.split_stations_mm in params.yaml")
    with open(PARAMS_PATH, "w", encoding="utf-8") as fh:
        fh.write(new_text)
    print("split stations written to params.yaml:", value)


# ---------------------------------------------------------------------------
# context: derived constants shared by the part builders
# ---------------------------------------------------------------------------
def _box(x0, x1, y0, y1, z0, z1):
    """Axis-aligned solid box."""
    return Part.makeBox(x1 - x0, y1 - y0, z1 - z0,
                        FreeCAD.Vector(x0, y0, z0))


def _footprint_z(wing, x_center, half_x, y_center, half_y, n=20):
    """Min lower-surface z and min upper-surface z over an x-y footprint."""
    z_lo = z_up = 1e9
    for i in range(n + 1):
        y = y_center - half_y + 2.0 * half_y * i / n
        for j in range(n + 1):
            x = x_center - half_x + 2.0 * half_x * j / n
            xc = wing.chord_frac_at_x(y, x)
            z_lo = min(z_lo, wing.surface_point(y, xc, -1).z)
            z_up = min(z_up, wing.surface_point(y, xc, 1).z)
    return z_lo, z_up


def make_context(params, wing):
    cad = params["cad"]
    geo = params["geometry"]
    cw = float(cad["center_half_width_mm"])
    r_spar = 0.5 * (float(cad["spar_od_mm"]) + float(cad["fit_clearance_mm"]))
    spar_end = wing.semispan - float(cad["spar_tip_offset_mm"])
    tunnel_end = spar_end + float(cad["spar_tunnel_end_extra_mm"])
    z_spar, z_lo, z_hi = L.choose_spar_z(wing, cw, tunnel_end, r_spar, margin=1.2)
    ctx = {
        "cw": cw,
        "r_spar": r_spar,
        "spar_end": spar_end,
        "tunnel_end": tunnel_end,
        "z_spar": z_spar,
        "z_feasible": (z_lo, z_hi),
        "slope": ((wing.spar_x(cw) - wing.spar_x(0.0)) / cw),
    }

    def spar_point(y):
        return FreeCAD.Vector(wing.spar_x(y), y, z_spar)

    ctx["spar_point"] = spar_point

    # -- elevon hinge, bevel and rod line (spec section 4) -----------------
    ev_y0 = float(geo["elevon_y_start_frac"]) * wing.semispan
    ev_y1 = float(geo["elevon_y_end_frac"]) * wing.semispan
    hinge_frac = 1.0 - float(geo["elevon_chord_frac"])
    hp0 = wing.surface_point(ev_y0, hinge_frac, +1)
    hp1 = wing.surface_point(ev_y1, hinge_frac, +1)
    hu = FreeCAD.Vector(hp1 - hp0)
    hu.normalize()
    # horizontal normal to the hinge line, pointing aft (+x)
    hd = FreeCAD.Vector(hu.y, -hu.x, 0.0)
    hd.normalize()
    zax = FreeCAD.Vector(0.0, 0.0, 1.0)
    gap = float(cad["hinge_gap_mm"])
    # half-space aft of the vertical hinge plane, truncated to the elevon span
    aft_tool = L.planar_prism(hp0, hu, zax, 160.0, half=900.0).common(
        _box(-300.0, 600.0, ev_y0, ev_y1, -200.0, 300.0))
    # lower-side V-bevel: plane through the hinge line, 30 deg from vertical,
    # offset hinge_gap_mm aft so the elevon's apex sits 1 mm behind the wing face
    bev = math.radians(float(cad["elevon_bevel_deg"]))
    bv = hd * math.sin(bev) - zax * math.cos(bev)
    bevel_tool = L.planar_prism(hp0 + hd * gap, hu, bv, 130.0, half=650.0)

    # D21: elevon_rod_chord_frac is x/c of the LOCAL WING CHORD from the LE
    # (the step-2a convention was a fraction of the elevon chord aft of the
    # hinge).  The small z offset lifts the straight rod line out of the
    # 30 deg lower bevel wedge.
    rod_xc = float(cad.get("elevon_rod_chord_frac", 0.40))
    rod_zo = [float(v) for v in cad.get("elevon_rod_z_offset_mm", [0.0, 0.0])]
    rp0 = wing.mid_point(ev_y0, rod_xc)
    rp0 = FreeCAD.Vector(rp0.x, rp0.y, rp0.z + rod_zo[0])
    rp1 = wing.mid_point(ev_y1, rod_xc)
    rp1 = FreeCAD.Vector(rp1.x, rp1.y, rp1.z + rod_zo[1])
    rod_vec = rp1 - rp0

    def rod_point(y):
        return rp0 + rod_vec * ((y - ev_y0) / (ev_y1 - ev_y0))

    rod_r = 0.5 * float(cad.get("elevon_rod_hole_d_mm", 2.3))
    rod_tool = L.cylinder(rod_r, rod_point(ev_y0 - 3.0),
                          rod_point(ev_y1 + 3.0))
    # horn boss chord position, independent of the rod (D21 moved the rod
    # close to the hinge; the horn stays at 40 % of the elevon chord)
    horn_xc = hinge_frac + float(geo["elevon_chord_frac"]) * float(
        cad.get("horn_chord_frac", 0.40))
    ctx["elevon"] = {
        "y0": ev_y0, "y1": ev_y1, "hinge_frac": hinge_frac,
        "p0": hp0, "p1": hp1, "u": hu, "d_aft": hd,
        "aft_tool": aft_tool, "bevel_tool": bevel_tool,
        "rod_xc": rod_xc, "rod_z_off": rod_zo, "rod_point": rod_point,
        "rod_vec": rod_vec, "rod_r": rod_r, "rod_tool": rod_tool,
        "horn_xc": horn_xc,
        "end_gap": float(cad.get("elevon_end_gap_mm", 1.5)),
    }

    # -- servo pocket, tab recesses and lead channel (spec section 4) ------
    sv_y = float(cad["servo_station_frac"]) * wing.semispan
    sv_xc = float(cad.get("servo_chord_frac", 0.50))
    sv_x = wing.surface_point(sv_y, sv_xc, +1).x
    dims = [float(v) for v in params["components"]["servo"]["body_mm"]]
    # task: 23 (L) x 11.5 (W) x 24 (H); 11.5 through the thickness and the
    # long axis (24) spanwise -> chord 23, thickness 11.5, span 24
    sv_chord, sv_thick, sv_span = dims[0], dims[1], dims[2]
    clr = float(cad.get("servo_pocket_clearance_mm", 0.5))
    half_x = 0.5 * sv_chord + clr
    half_y = 0.5 * sv_span + clr
    z_low, z_up = _footprint_z(wing, sv_x, half_x, sv_y, half_y)
    z_ceil = z_low + sv_thick + 2.0 * clr
    tab = float(cad.get("servo_tab_recess_mm", 6.0))
    tab_d = float(cad.get("servo_tab_recess_depth_mm", 1.5))
    pocket = _box(sv_x - half_x, sv_x + half_x, sv_y - half_y, sv_y + half_y,
                  z_low - 10.0, z_ceil)
    tab_in = _box(sv_x - half_x, sv_x + half_x, sv_y - half_y - tab,
                  sv_y - half_y, z_low - 10.0, z_low + tab_d)
    tab_out = _box(sv_x - half_x, sv_x + half_x, sv_y + half_y,
                   sv_y + half_y + tab, z_low - 10.0, z_low + tab_d)
    # lead channel: pocket inboard wall -> wing root face at the same chord frac
    x_root = wing.surface_point(cw, sv_xc, +1).x
    pa = FreeCAD.Vector(
        sv_x, sv_y - half_y,
        wing.mid_point(sv_y - half_y,
                       wing.chord_frac_at_x(sv_y - half_y, sv_x)).z)
    pb = FreeCAD.Vector(x_root, cw, wing.mid_point(cw, sv_xc).z)
    dch = pb - pa
    dch.normalize()
    lead_r = 0.5 * float(cad.get("lead_channel_d_mm", 6.0))
    lead = L.cylinder(lead_r, pa - dch * 1.5, pb + dch * 1.5)
    body = _box(sv_x - 0.5 * sv_chord, sv_x + 0.5 * sv_chord,
                sv_y - 0.5 * sv_span, sv_y + 0.5 * sv_span,
                z_low + clr, z_low + clr + sv_thick)
    shaft = FreeCAD.Vector(
        sv_x,
        sv_y - 0.5 * sv_span +
        float(cad.get("servo_shaft_frac_from_end", 0.25)) * sv_span,
        z_low + clr + 0.5 * sv_thick)
    hinge_x = wing.surface_point(sv_y, hinge_frac, +1).x
    # lead-channel continuation through CENTER_R (spec section 4 extension,
    # step 2b): same O6 section leaving S1's root-face point pb, running to a
    # blind end inside the centre section where the pod/hatch cavity will be
    ce = [float(v) for v in cad.get("lead_channel_center_end_mm", [150.0, 25.0])]
    ce_xc = wing.chord_frac_at_x(ce[1], ce[0])
    pe = FreeCAD.Vector(ce[0], ce[1], wing.mid_point(ce[1], ce_xc).z)
    dce = pe - pb
    dce.normalize()
    lead_center = L.cylinder(lead_r, pb - dce * 2.0, pe)
    ctx["servo"] = {
        "y": sv_y, "x": sv_x, "xc": sv_xc,
        "chord": sv_chord, "span": sv_span, "thick": sv_thick,
        "z_low": z_low, "z_up": z_up, "z_ceil": z_ceil,
        "skin_mm": z_up - z_ceil,
        "pocket": pocket, "tab_in": tab_in, "tab_out": tab_out,
        "lead": lead, "lead_r": lead_r, "lead_end": pb,
        "lead_center": lead_center, "lead_center_start": pb,
        "lead_center_end": pe,
        "body": body, "shaft": shaft,
        "forward_mm": hinge_x - float(shaft.x),
    }
    # fins (needs the wing tip surface; the shape is built after S3)
    ctx["fin"] = make_fin_context(wing, params)
    return ctx


# ---------------------------------------------------------------------------
# joint ribs
# ---------------------------------------------------------------------------
def joint_rib(shape, y_face, thickness, inward):
    """Fuse a 1.6 mm rib at a split face (spec section 3).

    The slab is taken from the part's own loft surface.  A rib built from the
    analytic section at an intermediate y sits a fraction of a mm outside the
    loft (the loft interpolates between stations), so fusing it produces a
    disjoint/protruding solid and a broken boolean.
    """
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


# ---------------------------------------------------------------------------
# outer-wing segments
# ---------------------------------------------------------------------------
def build_outer_segment(wing, params, ctx, ya, yb, index, splits):
    cad = params["cad"]
    name = "WING_R_S%d" % index
    shape = wing.loft(ya, yb)

    # 1.6 mm joint ribs, fused at every split face (spec section 3)
    rib_t = float(cad["joint_rib_thickness_mm"])
    shape = joint_rib(shape, ya, rib_t, +1)
    if yb < wing.semispan - 1e-6:
        shape = joint_rib(shape, yb, rib_t, -1)

    # main-spar tunnel (OD + clearance), straight along the spar axis.
    # The tool starts 3 mm outside each split face: the cylinder's flat cap is
    # perpendicular to the (swept) spar axis, so a cap flush with the part's
    # y face would leave a half-moon wall at the mouth.
    if ya < ctx["tunnel_end"] - 1e-9:
        y_start = ya - 3.0
        y_stop = min(yb + 3.0, ctx["tunnel_end"])
        tool = L.cylinder(ctx["r_spar"],
                          ctx["spar_point"](y_start),
                          ctx["spar_point"](y_stop))
        shape = shape.cut(tool)

    # root interface features (only S1, at the centre-section face)
    if abs(ya - ctx["cw"]) < 1e-6:
        # M3 bolt boss + heat-set insert hole at 0.45 c
        xb, zb = wing.chord_point(ya, float(cad["bolt_chord_frac"]))
        boss_r = 0.5 * float(cad["bolt_boss_d_mm"])
        boss_d = float(cad["bolt_boss_depth_mm"])
        shape = shape.fuse(L.cylinder(
            boss_r, FreeCAD.Vector(xb, ya, zb),
            FreeCAD.Vector(xb, ya + boss_d, zb)))
        insert_r = 0.5 * float(cad["insert_hole_d_mm"])
        insert_d = float(cad["insert_hole_depth_mm"])
        shape = shape.cut(L.cylinder(
            insert_r, FreeCAD.Vector(xb, ya - 0.5, zb),
            FreeCAD.Vector(xb, ya + insert_d, zb)))
        # anti-rotation pin hole at 0.62 c, 20 mm deep
        xp, zp = wing.chord_point(ya, float(cad["root_pin_chord_frac"]))
        shape = shape.cut(L.cylinder(
            0.5 * float(cad["root_pin_hole_d_mm"]),
            FreeCAD.Vector(xp, ya - 0.5, zp),
            FreeCAD.Vector(xp, ya + float(cad["root_pin_depth_mm"]), zp)))

    # Ø3.3 pin holes at glued joints (10 mm into this part)
    pin_hole_r = 0.5 * float(cad["joint_pin_hole_d_mm"])
    pin_depth = float(cad["joint_pin_depth_mm"])
    for ys in splits[1:-1]:
        if abs(ys - ya) < 1e-6:          # inboard glued face
            for frac in cad["joint_pin_chord_fracs"]:
                x, z = wing.chord_point(ys, float(frac))
                shape = shape.cut(L.cylinder(
                    pin_hole_r, FreeCAD.Vector(x, ys - 1.0, z),
                    FreeCAD.Vector(x, ys + pin_depth, z)))
        elif abs(ys - yb) < 1e-6:        # outboard glued face
            for frac in cad["joint_pin_chord_fracs"]:
                x, z = wing.chord_point(ys, float(frac))
                shape = shape.cut(L.cylinder(
                    pin_hole_r, FreeCAD.Vector(x, ys - pin_depth, z),
                    FreeCAD.Vector(x, ys + 1.0, z)))

    # fin pin holes in the tip segment (step 2b), 10 mm down from the surface
    if abs(yb - wing.semispan) < 1e-6:
        rh = 0.5 * float(cad.get("fin_pin_hole_d_mm", 3.3))
        dep = float(cad.get("fin_pin_depth_mm", 10.0))
        for p in ctx["fin"]["pins"]:
            shape = shape.cut(L.cylinder(
                rh, FreeCAD.Vector(p["x"], p["y"], p["z_surface"] + 1.0),
                FreeCAD.Vector(p["x"], p["y"], p["z_surface"] - dep)))

    # elevon cut: remove the material aft of the hinge line over the span
    ev = ctx["elevon"]
    if yb > ev["y0"] + 1e-6 and ya < ev["y1"] - 1e-6:
        shape = shape.cut(ev["aft_tool"])

    # servo pocket, tab recesses and lead channel (segment with the servo)
    sv = ctx["servo"]
    if ya - 1e-6 <= sv["y"] <= yb + 1e-6:
        shape = shape.cut(sv["pocket"])
        shape = shape.cut(sv["tab_in"])
        shape = shape.cut(sv["tab_out"])
        shape = shape.cut(sv["lead"])

    L.expect_valid(shape, name)
    return shape


# ---------------------------------------------------------------------------
# centre section (right)
# ---------------------------------------------------------------------------
def build_center_right(wing, params, ctx, splits):
    cad = params["cad"]
    name = "CENTER_R"
    cw = ctx["cw"]
    shape = wing.loft(0.0, cw)

    # joint rib at the outboard (wing-interface) face
    shape = joint_rib(shape, cw, float(cad["joint_rib_thickness_mm"]), -1)

    # M3 bolt boss in the root rib + Ø3.4 through-hole (spec section 3)
    xb, zb = wing.chord_point(cw, float(cad["bolt_chord_frac"]))
    boss_r = 0.5 * float(cad["bolt_boss_d_mm"])
    boss_d = float(cad["bolt_boss_depth_mm"])
    shape = shape.fuse(L.cylinder(
        boss_r, FreeCAD.Vector(xb, cw - boss_d, zb),
        FreeCAD.Vector(xb, cw, zb)))
    shape = shape.cut(L.cylinder(
        0.5 * float(cad["bolt_hole_d_mm"]),
        FreeCAD.Vector(xb, -1.0, zb), FreeCAD.Vector(xb, cw + 1.0, zb)))

    # matching Ø4.3 anti-rotation pin hole, 20 mm into the centre section
    xp, zp = wing.chord_point(cw, float(cad["root_pin_chord_frac"]))
    shape = shape.cut(L.cylinder(
        0.5 * float(cad["root_pin_hole_d_mm"]),
        FreeCAD.Vector(xp, cw - float(cad["root_pin_depth_mm"]), zp),
        FreeCAD.Vector(xp, cw + 1.0, zp)))

    # SPAR_JOINER pocket: joiner section + fit clearance, along the spar line
    clear = float(cad["fit_clearance_mm"])
    w, h = [float(v) for v in cad["joiner_section_mm"]]
    zb0 = float(cad["joiner_z_bottom_mm"])
    y_a, y_b = -1.0, cw + 1.0
    # spar_x(y) uses |y|, so extrapolate the y >= 0 line explicitly
    slope = (wing.spar_x(cw) - wing.spar_x(0.0)) / cw
    x_a = wing.spar_x(0.0) + slope * y_a
    x_b = wing.spar_x(0.0) + slope * y_b
    pocket = L.sheared_box(
        y_a, y_b, x_a, x_b,
        w + 2.0 * clear, zb0 - clear, zb0 + h + clear)
    shape = shape.cut(pocket)

    # servo lead-channel continuation (step 2b): S1 root-face exit to the
    # pod/hatch region, blind end inside the centre section
    shape = shape.cut(ctx["servo"]["lead_center"])

    # integration provisions (step 3), all in the y >= 0 half so the mirror
    # is exact: GPS pocket + pod alignment-pin holes on the centre side
    shape = shape.cut(PODS.gps_cut())
    shape = shape.cut(PODS.pin_holes_cut())

    # motor-mount saddle bolts: 2 x O3.2 vertical through-holes (D27: x=242,
    # aft of the battery bay rear wall at x=235)
    for yy in (-MOUNT.BOLT_Y_MM, MOUNT.BOLT_Y_MM):
        shape = shape.cut(L.cylinder(
            0.5 * MOUNT.BOLT_HOLE_D_MM,
            FreeCAD.Vector(MOUNT.BOLT_X_MM, yy, -40.0),
            FreeCAD.Vector(MOUNT.BOLT_X_MM, yy, 40.0)))

    # O6 drop from the lead-channel blind end through the lower skin; the
    # mirrored hole is created by the CENTER_L mirror.  The pod's bay ceiling
    # under this point is opened in build_document (the pod is a separate
    # printed part, so the wing hole alone would stop at the pod skin).
    ce = ctx["servo"]["lead_center_end"]
    ce_xc = wing.chord_frac_at_x(ce.y, ce.x)
    z_lo = float(wing.surface_point(ce.y, ce_xc, -1).z)
    lead_r = ctx["servo"]["lead_r"]
    shape = shape.cut(L.cylinder(
        lead_r, FreeCAD.Vector(ce.x, ce.y, float(ce.z) + lead_r + 1.0),
        FreeCAD.Vector(ce.x, ce.y, z_lo - 2.0)))
    ctx["servo"]["lead_drop"] = (float(ce.x), float(ce.y), z_lo)

    L.expect_valid(shape, name)
    return shape


# ---------------------------------------------------------------------------
# spar joiner (PETG V-block)
# ---------------------------------------------------------------------------
def build_spar_joiner(wing, params, ctx, splits):
    cad = params["cad"]
    name = "SPAR_JOINER"
    cw = ctx["cw"]
    w, h = [float(v) for v in cad["joiner_section_mm"]]
    zb0 = float(cad["joiner_z_bottom_mm"])

    right = L.sheared_box(0.0, cw, wing.spar_x(0.0), wing.spar_x(cw),
                          w, zb0, zb0 + h)
    left = L.mirror_shape(right)
    block = right.fuse(left)

    socket_r = 0.5 * (float(cad["spar_od_mm"]) +
                      float(cad["fit_clearance_mm"]))
    depth = float(cad["joiner_socket_mm"])
    for sign in (+1.0, -1.0):
        y_end = sign * cw
        p0 = ctx["spar_point"](y_end)
        # inward along the spar line, towards y = 0; x decreases on both
        # halves (the spar sweeps aft with |y|)
        d = FreeCAD.Vector(-ctx["slope"], -sign, 0.0)
        d.normalize()
        # start the tool outside the end face: the flat cap is perpendicular
        # to the tilted socket axis and would leave a half-moon wall
        p_out = p0 - d * 3.0
        p1 = p0 + d * depth
        block = block.cut(L.cylinder(socket_r, p_out, p1))

    L.expect_valid(block, name)
    return block


# ---------------------------------------------------------------------------
# reference bodies (REF group, not printed)
# ---------------------------------------------------------------------------
def build_spar_tube(wing, params, ctx):
    cad = params["cad"]
    od = float(cad["spar_od_mm"])
    tid = float(cad["spar_id_mm"])
    y_in = ctx["cw"] - float(cad["joiner_socket_mm"]) / math.sqrt(
        1.0 + ctx["slope"] ** 2)
    p0 = ctx["spar_point"](y_in)
    p1 = ctx["spar_point"](ctx["spar_end"])
    d = p1 - p0
    length = d.Length
    d.normalize()
    outer = L.cylinder(0.5 * od, p0, p1)
    inner = L.cylinder(0.5 * tid, p0 - d, p1 + d)
    tube = outer.cut(inner)
    L.expect_valid(tube, "SPAR_TUBE_R")
    return tube, length, y_in


def build_pins(wing, params, ctx, splits):
    """Return {name: shape} for the right-hand pins (REF)."""
    cad = params["cad"]
    out = {}
    cw = ctx["cw"]
    xp, zp = wing.chord_point(cw, float(cad["root_pin_chord_frac"]))
    depth = float(cad["root_pin_depth_mm"])
    out["PIN_ROOT_R"] = L.cylinder(
        0.5 * float(cad["root_pin_d_mm"]),
        FreeCAD.Vector(xp, cw - depth, zp),
        FreeCAD.Vector(xp, cw + depth, zp))
    jd = float(cad["joint_pin_depth_mm"])
    for j, ys in enumerate(splits[1:-1], start=1):
        for k, frac in enumerate(cad["joint_pin_chord_fracs"]):
            x, z = wing.chord_point(ys, float(frac))
            tag = "A" if k == 0 else "B"
            out["PIN_J%d%s_R" % (j, tag)] = L.cylinder(
                0.5 * float(cad["joint_pin_d_mm"]),
                FreeCAD.Vector(x, ys - jd, z),
                FreeCAD.Vector(x, ys + jd, z))
    for name, shape in out.items():
        L.expect_valid(shape, name)
    return out


# ---------------------------------------------------------------------------
# elevons and horn bosses (spec section 4)
# ---------------------------------------------------------------------------
def _horn_boss(wing, params, ctx):
    """10 x 6 x 8 boss on the elevon lower surface + the O2 horn hole.

    The boss hangs from the lower surface; the hole axis is spanwise and
    8 mm below the hinge line (simple pushrod clevis).
    """
    cad = params["cad"]
    ev = ctx["elevon"]
    bx, by, bz = [float(v) for v in cad["horn_boss_mm"]]
    y_s = ctx["servo"]["y"]
    x_c = float(wing.mid_point(y_s, ev["horn_xc"]).x)
    z_hi = -1e9
    for i in range(11):
        y = y_s - 0.5 * by + by * i / 10.0
        for j in range(11):
            x = x_c - 0.5 * bx + bx * j / 10.0
            z_hi = max(z_hi, wing.surface_point(
                y, wing.chord_frac_at_x(y, x), -1).z)
    top = z_hi + 0.3          # buried a little so the fuse is solid
    bottom = top - bz
    boss = _box(x_c - 0.5 * bx, x_c + 0.5 * bx,
                y_s - 0.5 * by, y_s + 0.5 * by, bottom, top)
    hinge_z = wing.surface_point(y_s, ev["hinge_frac"], +1).z
    hole_z = hinge_z - float(cad["horn_hole_below_hinge_mm"])
    hole_r = 0.5 * float(cad["horn_hole_d_mm"])
    hole = L.cylinder(hole_r,
                      FreeCAD.Vector(x_c, y_s - 0.5 * by - 1.0, hole_z),
                      FreeCAD.Vector(x_c, y_s + 0.5 * by + 1.0, hole_z))
    return boss, hole, (x_c, hinge_z, hole_z, bottom, top)


def build_elevons(wing, params, ctx, splits):
    """ELEVON_R_1..m: aft loft pieces, bevel, rod tunnel, horn boss."""
    ev = ctx["elevon"]
    gap = ev["end_gap"]
    inner = [s for s in splits if ev["y0"] + 1e-6 < s < ev["y1"] - 1e-6]
    bounds = [ev["y0"] + gap] + inner + [ev["y1"] - gap]
    y_s = ctx["servo"]["y"]
    out = {}
    pieces = []
    for i, (ya, yb) in enumerate(zip(bounds[:-1], bounds[1:]), 1):
        name = "ELEVON_R_%d" % i
        pieces.append((name, ya, yb))
        shape = wing.loft(ya, yb).common(ev["aft_tool"])
        shape = shape.cut(ev["bevel_tool"])
        if ya - 1e-6 <= y_s <= yb + 1e-6:
            boss, hole, info = _horn_boss(wing, params, ctx)
            shape = shape.fuse(boss)
            shape = shape.cut(hole)
            print("  horn boss on %s: x %.2f, hinge z %.2f, hole z %.2f, "
                  "boss z %.2f..%.2f" % (name, info[0], info[1], info[2],
                                         info[3], info[4]))
        shape = shape.cut(ev["rod_tool"])
        L.expect_valid(shape, name)
        print("built %-12s y %.2f..%.2f  vol %.0f mm3" %
              (name, ya, yb, shape.Volume))
        out[name] = shape
    ev["pieces"] = pieces
    return out


def build_elevon_rod(wing, params, ctx):
    """REF ELEVON_ROD_R: O3 carbon rod, flush with the elevon pieces."""
    ev = ctx["elevon"]
    r = 0.5 * float(params["cad"]["elevon_rod_mm"])
    p0 = ev["rod_point"](ev["y0"] + ev["end_gap"])
    p1 = ev["rod_point"](ev["y1"] - ev["end_gap"])
    rod = L.cylinder(r, p0, p1)
    L.expect_valid(rod, "ELEVON_ROD_R")
    return rod, (p1 - p0).Length


def build_servo_ref(ctx):
    """REF SERVO_R: the ES08MA II body box inside the pocket."""
    body = ctx["servo"]["body"]
    L.expect_valid(body, "SERVO_R")
    return body


def build_electronics_ref(params):
    """REF BATTERY / ESC / FC / GPS / CAMERA at the step-3 layout (D22/D24).

    Boxes are placed where the pod/centre-section bays put them; the masses
    used by the CG budget come from params.components (not the solid volume).
    """
    comp = params["components"]
    cad = params["cad"]
    out = {}

    # battery: tray centre x = cad.battery_x_center_mm, dims_max (108 x 35 x
    # 26), bottom on the pod bay floor z = -34.5; 35 wide, y -21..+14
    bx = float(cad["battery_x_center_mm"])
    bl, bw, bh = [float(v) for v in comp["battery"]["dims_max_mm"]]
    out["BATTERY"] = _box(bx - 0.5 * bl, bx + 0.5 * bl, -21.0, 14.0,
                          -34.5, -34.5 + bh)

    # ESC 60 x 8 x 25 on its edge beside the battery (+y side)
    out["ESC"] = _box(131.0, 191.0, 19.0, 27.0, -33.0, -8.0)

    # FC 44 x 29 x 12.7 in the pod front, on the four M2 bosses
    _fl, fw, _fh = [float(v) for v in comp["fc"]["dims_mm"]]
    out["FC"] = _box(-42.0, 2.0, -0.5 * fw, 0.5 * fw, -30.5, -17.8)

    # GPS 20 x 20 x 12.4 in the centre-section pocket, 0.6 above its floor
    _gl, gw, _gh = [float(v) for v in comp["gps"]["dims_mm"]]
    out["GPS"] = _box(21.0, 41.0, -0.5 * gw, 0.5 * gw, -4.0, 8.4)

    # camera 19 x 19 (lens face) x 20 (depth) in the 15 deg nose-up pocket;
    # 0.2 mm clearance in y/z, front face flush with the pocket mouth
    cam = _box(-70.0, -50.0, -9.5, 9.5, -21.5, -2.5)
    cam.rotate(FreeCAD.Vector(-60.0, 0.0, -12.0),
               FreeCAD.Vector(0.0, 1.0, 0.0), 15.0)
    out["CAMERA"] = cam

    for name, shape in out.items():
        L.expect_valid(shape, name)
    return out


# ---------------------------------------------------------------------------
# fins (spec section 5) and the fin-to-tip pins
# ---------------------------------------------------------------------------
def make_fin_context(wing, params):
    """Fin planform, root plane, conformal-root tool and pin positions."""
    cad = params["cad"]
    fin = params["geometry"]["fin"]
    c_root = float(fin["root_chord_mm"])
    c_tip = float(fin["tip_chord_mm"])
    height = float(fin["height_mm"])
    sweep = math.radians(float(fin["sweep_le_deg"]))
    af = L.Airfoil(
        os.path.join(L.AIRFOIL_DIR, str(fin["airfoil"]).lower() + ".dat"),
        n_points=int(cad.get("airfoil_points", L.DEFAULT_AIRFOIL_POINTS)),
        te_blend_frac=float(cad.get("airfoil_te_blend_frac",
                                    L.DEFAULT_TE_BLEND_FRAC)))
    y_tip = wing.semispan
    # tip LE as built (the section is twisted, so the visible LE is a little
    # aft of the untwisted planform x_le); the fin must start at this LE or
    # its front sliver would sit ahead of the conformal-root cutter
    x0 = min(p.x for p in wing.section_points(y_tip))
    xc_max = min(1.0, c_root / wing.chord(y_tip))
    # highest point of the wing tip upper surface over the fin root chord
    z0 = -1e9
    for i in range(61):
        z0 = max(z0, wing.surface_point(y_tip, xc_max * i / 60.0, +1).z)
    z1 = z0 + height
    x1 = x0 + height * math.tan(sweep)
    te_wing = x0 + wing.chord(y_tip) * math.cos(
        math.radians(wing.twist_deg(y_tip)))
    y_pin = y_tip - float(cad.get("fin_pin_y_inset_mm", 1.8))
    pins = []
    for frac in cad.get("fin_pin_chord_fracs", [0.25, 0.35]):
        x = x0 + float(frac) * c_root
        xc = wing.chord_frac_at_x(y_pin, x)
        pins.append({"x": x, "y": y_pin,
                     "z_surface": float(wing.surface_point(y_pin, xc, +1).z)})
    return {"airfoil": af, "y_tip": y_tip, "x0": x0, "z0": z0, "z1": z1,
            "x1": x1, "c_root": c_root, "c_tip": c_tip, "height": height,
            "sweep_deg": math.degrees(sweep), "te_root": x0 + c_root,
            "te_wing": te_wing, "pins": pins,
            "te_thickness": wing.te_thickness}


def _fin_section_wire(fctx, z, chord, x_le):
    """Closed NACA0008 section in the horizontal plane z (chord along +x)."""
    af = fctx["airfoil"]
    pts = []
    for xc, zc, side in af.profile:
        y = zc * chord + side * 0.5 * fctx["te_thickness"] * af._te_factor(xc)
        pts.append(FreeCAD.Vector(x_le + xc * chord, fctx["y_tip"] + y, z))
    i_le = min(range(len(pts)), key=lambda i: pts[i].x)
    cu = Part.BSplineCurve()
    cu.interpolate(pts[:i_le + 1], False)
    cl = Part.BSplineCurve()
    cl.interpolate(pts[i_le:], False)
    te_edge = Part.LineSegment(pts[-1], pts[0]).toShape()
    wire = Part.Wire([cu.toShape(), cl.toShape(), te_edge])
    if not wire.isClosed():
        raise ValueError("fin section at z=%.3f is not closed" % z)
    return wire


def _below_tip_surface_tool(wing, fctx):
    """Solid below the wing tip upper surface, wide enough for the fin root."""
    y = fctx["y_tip"]
    pts = wing.section_points(y)
    i_le = min(range(len(pts)), key=lambda i: pts[i].x)
    upper = pts[:i_le + 1]          # upper TE -> LE
    z_min = fctx["z0"] - 60.0
    poly = list(upper) + [
        FreeCAD.Vector(upper[-1].x, y, z_min),
        FreeCAD.Vector(upper[0].x, y, z_min),
        upper[0]]
    face = Part.Face(Part.makePolygon(poly))
    face.translate(FreeCAD.Vector(0.0, -15.0, 0.0))
    return face.extrude(FreeCAD.Vector(0.0, 30.0, 0.0))


def build_fin(wing, params, fctx, wing_tip_shape):
    """FIN_R: NACA0008 loft, conformal root on the tip upper surface, pins."""
    cad = params["cad"]
    n = max(1, int(math.ceil(fctx["height"] / 60.0)))
    wires = []
    for i in range(n + 1):
        t = float(i) / n
        z = fctx["z0"] + (fctx["z1"] - fctx["z0"]) * t
        c = fctx["c_root"] + (fctx["c_tip"] - fctx["c_root"]) * t
        x = fctx["x0"] + (fctx["x1"] - fctx["x0"]) * t
        wires.append(_fin_section_wire(fctx, z, c, x))
    fin = Part.makeLoft(wires, solid=True, ruled=False, closed=False)
    L.expect_valid(fin, "FIN_R loft")

    # root skirt: the root section extruded down, then cut conformally
    skirt = Part.Face(wires[0]).extrude(FreeCAD.Vector(
        0.0, 0.0, -float(cad.get("fin_root_skirt_mm", 15.0))))
    fin = fin.fuse(skirt)
    fin = fin.cut(_below_tip_surface_tool(wing, fctx))
    # exact cut against the real tip segment: the fin and WING_R_S3 then
    # share the conformal root face and have zero common volume
    fin = fin.cut(wing_tip_shape)
    L.expect_valid(fin, "FIN_R conformal root")

    # 1.6 mm root rib face: a slab from the part's own solid at the root,
    # fused (same convention as the joint ribs; no volume change in the
    # solid model, the slicer closes the root face)
    rib_t = float(cad.get("fin_root_rib_mm", 1.6))
    rib = fin.common(_box(-100.0, 700.0, fctx["y_tip"] - 20.0,
                          fctx["y_tip"] + 20.0, fctx["z0"] - rib_t,
                          fctx["z0"]))
    if not rib.isNull() and rib.Volume > 0.0:
        fin = fin.fuse(rib)

    # 2 x O3.3 pin holes, 10 mm up into the fin
    depth = float(cad.get("fin_pin_depth_mm", 10.0))
    rh = 0.5 * float(cad.get("fin_pin_hole_d_mm", 3.3))
    for p in fctx["pins"]:
        fin = fin.cut(L.cylinder(
            rh, FreeCAD.Vector(p["x"], p["y"], p["z_surface"] - 1.0),
            FreeCAD.Vector(p["x"], p["y"], p["z_surface"] + depth)))
    L.expect_valid(fin, "FIN_R")
    return fin


def build_fin_pins(params, fctx):
    """REF: two O3.0 pins through the fin root, 10 mm each side."""
    cad = params["cad"]
    r = 0.5 * float(cad.get("fin_pin_d_mm", 3.0))
    depth = float(cad.get("fin_pin_depth_mm", 10.0))
    out = {}
    for i, p in enumerate(fctx["pins"], start=1):
        name = "PIN_FIN%d_R" % i
        out[name] = L.cylinder(
            r, FreeCAD.Vector(p["x"], p["y"], p["z_surface"] - depth),
            FreeCAD.Vector(p["x"], p["y"], p["z_surface"] + depth))
        L.expect_valid(out[name], name)
    return out


def lead_center_check(wing, params, ctx, step=2.0):
    """Skin, joiner-pocket and spar-socket clearances of the CENTER_R lead."""
    cad = params["cad"]
    sv = ctx["servo"]
    pa = sv["lead_center_start"]
    pb = sv["lead_center_end"]
    d = pb - pa
    length = d.Length
    d.normalize()
    r = sv["lead_r"]
    clear = float(cad["fit_clearance_mm"])
    w, h = [float(v) for v in cad["joiner_section_mm"]]
    zb0 = float(cad["joiner_z_bottom_mm"])
    z_bot, z_top = zb0 - clear, zb0 + h + clear
    worst_skin = (1e9, None)
    worst_pocket = (1e9, None)
    worst_spar = (1e9, None)
    n = max(1, int(math.ceil(length / step)))
    for i in range(n + 1):
        p = pa + d * (length * i / n)
        xc = wing.chord_frac_at_x(p.y, p.x)
        zu = wing.surface_point(p.y, xc, 1).z
        zl = wing.surface_point(p.y, xc, -1).z
        m = min(zu - (p.z + r), (p.z - r) - zl)
        if m < worst_skin[0]:
            worst_skin = (m, p.y)
        xs = wing.spar_x(p.y)
        dx = max(xs - 0.5 * w - clear - p.x,
                 p.x - (xs + 0.5 * w + clear), 0.0)
        dz = max(z_bot - p.z, p.z - z_top, 0.0)
        dp = math.hypot(dx, dz) - r
        if dp < worst_pocket[0]:
            worst_pocket = (dp, p.y)
        ds = math.hypot(p.x - xs, p.z - ctx["z_spar"]) - (r + ctx["r_spar"])
        if ds < worst_spar[0]:
            worst_spar = (ds, p.y)
    xb, zb = wing.chord_point(ctx["cw"], float(cad["bolt_chord_frac"]))
    d_bolt = math.hypot(pa.x - xb, pa.z - zb) - \
        (r + 0.5 * float(cad["bolt_boss_d_mm"]))
    xp, zp = wing.chord_point(ctx["cw"], float(cad["root_pin_chord_frac"]))
    d_pin = math.hypot(pa.x - xp, pa.z - zp) - \
        (r + 0.5 * float(cad["root_pin_hole_d_mm"]))
    return length, worst_skin, worst_pocket, worst_spar, d_bolt, d_pin


def lead_channel_check(wing, params, ctx, step=2.0):
    """Skin and spar/bolt/pin clearances along the servo lead channel."""
    cad = params["cad"]
    sv = ctx["servo"]
    hy = 0.5 * sv["span"] + float(cad.get("servo_pocket_clearance_mm", 0.5))
    pa = FreeCAD.Vector(
        sv["x"], sv["y"] - hy,
        wing.mid_point(sv["y"] - hy,
                       wing.chord_frac_at_x(sv["y"] - hy, sv["x"])).z)
    x_root = wing.surface_point(ctx["cw"], sv["xc"], +1).x
    pb = FreeCAD.Vector(x_root, ctx["cw"], wing.mid_point(ctx["cw"],
                                                          sv["xc"]).z)
    d = pb - pa
    length = d.Length
    d.normalize()
    r = sv["lead_r"]
    worst_skin = (1e9, None)
    worst_spar = (1e9, None)
    n = max(1, int(math.ceil(length / step)))
    for i in range(n + 1):
        p = pa + d * (length * i / n)
        xc = wing.chord_frac_at_x(p.y, p.x)
        zu = wing.surface_point(p.y, xc, 1).z
        zl = wing.surface_point(p.y, xc, -1).z
        m = min(zu - (p.z + r), (p.z - r) - zl)
        if m < worst_skin[0]:
            worst_skin = (m, p.y)
        ds = math.hypot(p.x - wing.spar_x(p.y), p.z - ctx["z_spar"]) - \
            (r + ctx["r_spar"])
        if ds < worst_spar[0]:
            worst_spar = (ds, p.y)
    xb, zb = wing.chord_point(ctx["cw"], float(cad["bolt_chord_frac"]))
    d_bolt = math.hypot(pb.x - xb, pb.z - zb) - \
        (r + 0.5 * float(cad["bolt_boss_d_mm"]))
    xp, zp = wing.chord_point(ctx["cw"], float(cad["root_pin_chord_frac"]))
    d_pin = math.hypot(pb.x - xp, pb.z - zp) - \
        (r + 0.5 * float(cad["root_pin_hole_d_mm"]))
    return length, worst_skin, worst_spar, d_bolt, d_pin


# ---------------------------------------------------------------------------
# params spreadsheet
# ---------------------------------------------------------------------------
def _flatten(prefix, value, rows):
    if isinstance(value, dict):
        for key, sub in value.items():
            _flatten(prefix + "." + str(key) if prefix else str(key), sub, rows)
    elif isinstance(value, (list, tuple)):
        if any(isinstance(v, (dict, list, tuple)) for v in value):
            rows.append((prefix, str(list(value))))
        else:
            rows.append((prefix, ", ".join("%g" % v if isinstance(v, (int, float))
                                           else str(v) for v in value)))
    else:
        rows.append((prefix, value))


def add_params_sheet(doc, params):
    sheet = doc.addObject("Spreadsheet::Sheet", "Params")
    rows = [("parameter", "value")]
    for section in ("meta", "requirements", "constraints", "geometry", "cad",
                    "components"):
        if section in params:
            _flatten(section, params[section], rows)
    for i, (key, value) in enumerate(rows, start=1):
        sheet.set("A%d" % i, str(key))
        sheet.set("B%d" % i, str(value))
    sheet.set("D1", "read-only mirror of params.yaml (generated by fw1_build.py)")
    return sheet


# ---------------------------------------------------------------------------
# document assembly
# ---------------------------------------------------------------------------
def _mirror_name(name):
    if name.endswith("_R"):
        return name[:-2] + "_L"
    if "_R_" in name:
        return name.replace("_R_", "_L_", 1)
    return None


def _pocket_skin_margin(wing, params, ctx):
    """Minimum skin left between the joiner pocket walls and the airfoil."""
    cad = params["cad"]
    clear = float(cad["fit_clearance_mm"])
    w, h = [float(v) for v in cad["joiner_section_mm"]]
    zb0 = float(cad["joiner_z_bottom_mm"])
    z_bot, z_top = zb0 - clear, zb0 + h + clear
    worst = (1e9, None)
    y = 0.0
    cw = ctx["cw"]
    while y <= cw + 1e-9:
        xs = wing.spar_x(y)
        for v in wing.section_points(y):
            if abs(v.x - xs) <= 0.5 * w + clear:
                if v.z >= z_top:
                    m = v.z - z_top          # material above the pocket
                elif v.z <= z_bot:
                    m = z_bot - v.z          # material below the pocket
                else:
                    m = 0.0                  # pocket would break out sideways
                if m < worst[0]:
                    worst = (m, y)
        y += 10.0
    return worst


def build_document():
    t_start = time.time()
    params = L.load_params()
    wing = L.Wing(params)
    print("params: span %.1f mm, c_root %.2f, c_tip %.2f, sweep %.1f deg, "
          "washout %.1f deg" % (wing.span, wing.c_root, wing.c_tip,
                                wing.sweep_deg, wing.washout_deg))
    print("airfoil: %d cosine-spaced contour points" % wing.airfoil.n_points)
    if wing.airfoil_warning:
        print("WARNING:", wing.airfoil_warning)

    splits = choose_split_stations(params, wing)
    ctx = make_context(params, wing)
    print("spar: z_offset = %.3f mm (feasible %.3f..%.3f), tunnel r = %.2f, "
          "spar end y = %.1f, tunnel end y = %.1f" %
          (ctx["z_spar"], ctx["z_feasible"][0], ctx["z_feasible"][1],
           ctx["r_spar"], ctx["spar_end"], ctx["tunnel_end"]))

    printed = {}
    for i in range(len(splits) - 1):
        name = "WING_R_S%d" % (i + 1)
        printed[name] = build_outer_segment(
            wing, params, ctx, splits[i], splits[i + 1], i + 1, splits)
        print("built %-12s y %.2f..%.2f  vol %.0f mm3" %
              (name, splits[i], splits[i + 1], printed[name].Volume))
    printed["CENTER_R"] = build_center_right(wing, params, ctx, splits)
    print("built %-12s vol %.0f mm3" % ("CENTER_R", printed["CENTER_R"].Volume))
    printed["SPAR_JOINER"] = build_spar_joiner(wing, params, ctx, splits)
    print("built %-12s vol %.0f mm3" %
          ("SPAR_JOINER", printed["SPAR_JOINER"].Volume))

    printed.update(build_elevons(wing, params, ctx, splits))

    # fin (step 2b): conformal root on the finished tip segment
    fctx = ctx["fin"]
    printed["FIN_R"] = build_fin(wing, params, fctx, printed["WING_R_S3"])
    print("built %-12s vol %.0f mm3  root chord %.1f at x %.2f..%.2f, "
          "tip x %.2f..%.2f, z %.2f..%.2f" %
          ("FIN_R", printed["FIN_R"].Volume, fctx["c_root"], fctx["x0"],
           fctx["te_root"], fctx["x1"], fctx["x1"] + fctx["c_tip"],
           fctx["z0"], fctx["z1"]))
    print("fin root TE %.2f vs wing tip TE %.2f (%.2f mm margin)" %
          (fctx["te_root"], fctx["te_wing"], fctx["te_wing"] - fctx["te_root"]))
    for i, p in enumerate(fctx["pins"], start=1):
        print("fin pin %d: x %.2f, y %.2f, tip surface z %.2f" %
              (i, p["x"], p["y"], p["z_surface"]))

    # mirrors of the finished right parts
    for name in list(printed):
        lname = _mirror_name(name)
        if lname:
            printed[lname] = L.expect_valid(L.mirror_shape(printed[name]), lname)
    print("mirrored: %s" % ", ".join(sorted(n for n in printed if "_L" in n)))

    # reference bodies
    tube_r, tube_len, tube_y_in = build_spar_tube(wing, params, ctx)
    pins = build_pins(wing, params, ctx, splits)
    ev_rod, ev_rod_len = build_elevon_rod(wing, params, ctx)
    servo_ref = build_servo_ref(ctx)
    ref = {"SPAR_TUBE_R": tube_r, "ELEVON_ROD_R": ev_rod,
           "SERVO_R": servo_ref}
    ref.update(pins)
    ref.update(build_fin_pins(params, fctx))
    for name in list(ref):
        ref[_mirror_name(name)] = L.expect_valid(
            L.mirror_shape(ref[name]), _mirror_name(name))
    print("spar tube: y %.2f..%.2f, actual length %.2f mm, OD %.1f / ID %.1f" %
          (tube_y_in, ctx["spar_end"], tube_len,
           float(params["cad"]["spar_od_mm"]), float(params["cad"]["spar_id_mm"])))

    # -- integration (step 3): pod, hatch, motor mount, electronics REF -----
    # The pod must conform to the centre section's OUTER surface.  Passing
    # the final CENTER_R/L to pod_body makes the pod fill their internal
    # voids (joiner pocket 5895 mm3, GPS/pin/bolt holes, lead drop) and
    # splits it into 3 solids; fw1_pod was only tested on a plain centre
    # prism.  The outer envelope is the same loft CENTER_R is built from,
    # so the pod's contact surface is identical to the final parts.
    centers = [wing.loft(0.0, ctx["cw"])]
    centers.append(L.expect_valid(L.mirror_shape(centers[0]),
                                  "CENTER_ENV_L"))
    pod = PODS.pod_body(centers)
    # open the pod's ESC-bay ceiling under the lead drop (the wing-side O6
    # hole ends at the lower skin; the pod band above the bay is separate)
    ce = ctx["servo"]["lead_center_end"]
    z_lo = ctx["servo"]["lead_drop"][2]
    esc_top = float(PODS.bay_cutters()["esc"].BoundBox.ZMax)   # -6.5
    pod = pod.cut(L.cylinder(
        ctx["servo"]["lead_r"],
        FreeCAD.Vector(ce.x, ce.y, z_lo + 1.0),
        FreeCAD.Vector(ce.x, ce.y, esc_top - 1.0)))
    # O8 motor-wire tunnel (D27): the pod tail now reaches x=250, so the
    # hole runs from the battery bay through the tail and exits at the rear
    # face; the wires then run externally to the motor (D26)
    wire = L.cylinder(4.0, FreeCAD.Vector(185.0, 0.0, -8.0),
                      FreeCAD.Vector(252.0, 0.0, -8.0))
    pod = pod.cut(wire)
    # D28: split into POD_F (x < 100) and POD_R (x >= 100), glued butt joint
    pod_f, pod_r = PODS.split_body(pod)
    # D28: saddle bolts through POD_R (O3.2) with a O6.5 x 3 mm nut
    # counterbore from the pod underside
    fw_front = float(params["cad"]["firewall_x_mm"][0])
    _zlo, zhi = MOUNT.saddle_z_range(
        wing, MOUNT.SADDLE_X0_MM, fw_front, MOUNT.SADDLE_HALF_Y_MM)
    bolt_top = zhi + MOUNT.SADDLE_SKIN_MM
    saddle_bolts = {}
    z_bot_bolt = PODS.bottom_z(MOUNT.BOLT_X_MM)
    for yy in (-MOUNT.BOLT_Y_MM, MOUNT.BOLT_Y_MM):
        pod_r = pod_r.cut(L.cylinder(
            0.5 * MOUNT.BOLT_HOLE_D_MM,
            FreeCAD.Vector(MOUNT.BOLT_X_MM, yy, -40.0),
            FreeCAD.Vector(MOUNT.BOLT_X_MM, yy, 40.0)))
        pod_r = pod_r.cut(PODS.cyl(MOUNT.BOLT_X_MM, yy, z_bot_bolt - 1.0,
                                   z_bot_bolt + 3.0, 3.25))
        saddle_bolts["BOLT_R" if yy > 0 else "BOLT_L"] = L.cylinder(
            1.5, FreeCAD.Vector(MOUNT.BOLT_X_MM, yy, bolt_top),
            FreeCAD.Vector(MOUNT.BOLT_X_MM, yy, bolt_top - 35.0))
    printed["POD_F"] = L.expect_valid(pod_f, "POD_F")
    printed["POD_R"] = L.expect_valid(pod_r, "POD_R")
    printed["HATCH_F"] = L.expect_valid(PODS.hatch_front(centers), "HATCH_F")
    printed["HATCH_R"] = L.expect_valid(PODS.hatch_rear(centers), "HATCH_R")
    mount, plate, mount_refs = MOUNT.build_motor_mount(
        printed["CENTER_R"], printed["CENTER_L"], params)
    # trim the saddle to the pod's rear fairing (the module only conforms to
    # the wing; without this the saddle overlaps the pod by ~793 mm3)
    mount = mount.cut(pod).cut(wire)
    printed["MOTOR_MOUNT"] = L.expect_valid(mount, "MOTOR_MOUNT")
    printed["MOTOR_PLATE"] = L.expect_valid(plate, "MOTOR_PLATE")
    print("built POD_F vol %.0f mm3; POD_R vol %.0f mm3; HATCH_F vol %.0f "
          "mm3; HATCH_R vol %.0f mm3" %
          (printed["POD_F"].Volume, printed["POD_R"].Volume,
           printed["HATCH_F"].Volume, printed["HATCH_R"].Volume))
    print("built MOTOR_MOUNT vol %.0f mm3 (saddle trimmed to the pod); "
          "MOTOR_PLATE vol %.0f mm3" %
          (printed["MOTOR_MOUNT"].Volume, printed["MOTOR_PLATE"].Volume))
    ref.update(mount_refs)
    ref.update(saddle_bolts)
    ref.update(build_electronics_ref(params))

    # checks reported by this step
    clear = L.spar_clearance_check(wing, ctx["z_spar"], ctx["r_spar"],
                                   ctx["cw"], ctx["tunnel_end"], step=20.0)
    print("spar tunnel clearance: min %.2f mm at y=%.1f (below %.2f, above "
          "%.2f), %d stations" % (clear["min_mm"], clear["y_mm"],
                                  clear["below_mm"], clear["above_mm"],
                                  clear["n_stations"]))
    if clear["min_mm"] < 1.2:
        print("WARNING: spar tunnel clearance below 1.2 mm")
    pm, py = _pocket_skin_margin(wing, params, ctx)
    print("joiner pocket: min skin margin %.2f mm at y=%.1f" % (pm, py if py is not None else -1))

    # step-2a/2b checks reported by this build
    ev = ctx["elevon"]
    worst = (1e9, None, None, None)
    for name, ya, yb in ev["pieces"]:
        res = L.rod_wall_sampled(printed[name], ev["rod_point"], ya, yb,
                                 ev["rod_r"], station=5.0, dz=0.05)
        if res[0] < worst[0]:
            worst = res
    rw, rwy, wb, wa = worst
    min_wall = float(params["constraints"]["min_wall_mm"])
    print("elevon rod: O%.1f tunnel at x/c %.3f of the local wing chord, "
          "z offset %+.2f/%+.2f mm, min wall %.2f mm at y=%.1f "
          "(below %.2f, above %.2f; hard limit %.2f)" % (
              2.0 * ev["rod_r"], ev["rod_xc"], ev["rod_z_off"][0],
              ev["rod_z_off"][1], rw, rwy, wb, wa, min_wall))
    if rw < min_wall:
        print("ERROR: elevon rod tunnel wall below the %.2f mm hard limit"
              % min_wall)
    sv = ctx["servo"]
    print("servo: body %.1f (chord) x %.1f (span) x %.1f (thick) at "
          "(x=%.2f, y=%.2f); pocket ceiling z %.2f; skin above %.2f mm" % (
              sv["chord"], sv["span"], sv["thick"], sv["x"], sv["y"],
              sv["z_ceil"], sv["skin_mm"]))
    print("servo shaft (ASSUMPTION, 1/4 from the inboard end, centred on "
          "width): (x=%.2f, y=%.2f, z=%.2f), %.2f mm forward of the hinge "
          "line (min %.1f)" % (sv["shaft"].x, sv["shaft"].y, sv["shaft"].z,
                               sv["forward_mm"],
                               float(params["cad"]["servo_shaft_forward_min_mm"])))
    (ll, lskin, lspar, lbolt, lpin) = lead_channel_check(wing, params, ctx)
    print("lead channel: O%.1f, %.1f mm long, min skin %.2f mm at y=%.1f, "
          "spar clearance %.2f, bolt %.2f, root pin %.2f" % (
              2.0 * sv["lead_r"], ll, lskin[0], lskin[1], lspar[0],
              lbolt, lpin))
    (cll, cskin, cpocket, cspar, cbolt, cpin) = lead_center_check(
        wing, params, ctx)
    print("lead channel (centre): O%.1f, %.1f mm long to (%.1f, %.1f), min "
          "skin %.2f mm at y=%.1f, joiner pocket %.2f, spar socket %.2f, "
          "bolt %.2f, root pin %.2f" % (
              2.0 * sv["lead_r"], cll, sv["lead_center_end"].x,
              sv["lead_center_end"].y, cskin[0], cskin[1], cpocket[0],
              cspar[0], cbolt, cpin))
    print("elevon rod REF: O%.1f, length %.2f mm" % (
        float(params["cad"]["elevon_rod_mm"]), ev_rod_len))

    # document
    doc = FreeCAD.newDocument("FW1")
    for name in sorted(printed):
        obj = doc.addObject("Part::Feature", name)
        obj.Shape = printed[name]
        obj.Label = name
    ref_group = doc.addObject("App::DocumentObjectGroup", "REF")
    for name in sorted(ref):
        obj = doc.addObject("Part::Feature", name)
        obj.Shape = ref[name]
        obj.Label = name
        ref_group.addObject(obj)
    add_params_sheet(doc, params)
    doc.recompute()
    doc.saveAs(DOC_PATH)
    print("saved %s  (%.1fs total)" % (DOC_PATH, time.time() - t_start))

    # printed mass with the spec 8.7 formula
    total = 0.0
    for name in sorted(printed):
        mat_key, material = L.material_key_for(name, params)
        m = L.print_mass_g(printed[name], material, params)
        total += m
        print("mass %-12s %-10s %8.2f g" % (name, material, m))
    print("total printed mass so far: %.2f g" % total)
    return doc


# freecadcmd executes this file with __name__ set to the file stem (not
# "__main__"), so run unconditionally.
build_document()
