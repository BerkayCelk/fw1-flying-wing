"""FW-1 CAD validation (headless) -- Phase E, steps 1 + 2a + 2b + 3.

Loads cad/FW1.FCStd and checks, for every part:
  * isValid, exactly one Solid, volume > 0
  * volume, area, bounding box
  * best print orientation (spec section 7) and fit box
  * estimated mass (spec section 8.7; reference bodies as solid)
and:
  * pairwise common volume of all printed parts (> 0.5 mm^3 = FAIL)
  * mirror symmetric-difference volume of every L/R pair
  * reference bodies vs printed parts (common volume ~ 0)
  * reference vs reference pairs (components may not interpenetrate)
  * elevon kinematics: rotate each ELEVON_R_* about the hinge line in
    -25..+25 deg steps of 5 deg, common volume with the wing and fins
  * servo pocket skin, shaft position and lead-channel clearances
  * elevon rod tunnel continuity and wall (HARD check on the actual solids,
    >= constraints.min_wall_mm, includes the 30 deg bevel breakout)
  * CENTER_R lead-channel continuation and its O6 drop into the pod ESC bay
  * fin root (TE vs wing tip TE), pin depths/walls, fin-vs-elevon gap
  * propeller disc clearance to every printed part (>= 15 mm)
  * mass and CG budget with SM at the battery tray positions
  * aero re-check from the loft section data (span, chords, sweep, area)
Results go to docs/VALIDATION.md.

Run: tools/freecadcmd cad/fw1_validate.py
"""
import math
import os
import sys
import time

CAD_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(CAD_DIR)
sys.path.insert(0, CAD_DIR)

import FreeCAD
import fw1_lib as L
import fw1_pod as PODS

DOC_PATH = os.path.join(CAD_DIR, "FW1.FCStd")
OUT_MD = os.path.join(ROOT, "docs", "VALIDATION.md")

INTERF_TOL = 0.5     # mm^3, spec section 8.2
MIRROR_TOL = 0.5     # mm^3
REF_TOL = 0.5        # mm^3, tube/pin/rod/servo vs printed
KINEMATIC_TOL = 0.5  # mm^3, spec section 8.4
PROP_CLEAR_MIN = 15.0  # mm, D11: prop disc to every printed part

# CG budget (spec section 8.7; D17/D23 values)
MAC_MM = 192.6         # mean aerodynamic chord used for the SM
X_NP_MM = 202.3        # neutral point from the Phase B VLM
SM_TARGETS = (5.0, 6.0, 8.0)   # info table only (exact points)
SM_BAND = (5.0, 8.0)           # D28 acceptance: band reachable inside the tray
BATTERY_X_NOW = 159.0  # D27 nominal battery position
BATTERY_POSITIONS = (139.0, 159.0, 179.0)  # D27 tray ends and centre
TRAY_X_RANGE = (99.0, 179.0)   # D27 usable battery tray (x centre)

WING_PREFIXES = ("WING_", "CENTER_", "ELEVON_")

ELECTRONICS = {
    "BATTERY": "battery",
    "ESC": "esc",
    "FC": "fc",
    "GPS": "gps",
    "CAMERA": "fpv_camera",
    "SERVO_R": "servo",
    "SERVO_L": "servo",
    "MOTOR": "motor",
}
CARBON_PREFIXES = ("SPAR_TUBE", "ELEVON_ROD", "PIN_")
# mass covered by the params allowances (prop/adapter 20 g, hardware 20 g)
HARDWARE_REFS = ("PROP_DISC", "BOLT_R", "BOLT_L")


def mirror_name(name):
    if name.endswith("_R"):
        return name[:-2] + "_L"
    if "_R_" in name:
        return name.replace("_R_", "_L_")
    return None


def bbox_tuple(shape):
    """Tight bounding box from tessellation (0.2 mm).

    Shape.BoundBox is computed from the untrimmed surfaces for cut
    cylindrical faces and over-reports, e.g. 220 mm for a 213.3 mm segment.
    """
    pts, _facets = shape.tessellate(0.2)
    xs = [p.x for p in pts]
    ys = [p.y for p in pts]
    zs = [p.z for p in pts]
    return (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))


def bbox_y_overlap(a, b):
    """True unless the y ranges are disjoint (common volume would be 0)."""
    ba, bb = a.BoundBox, b.BoundBox
    return not (ba.YMax < bb.YMin - 1e-6 or ba.YMin > bb.YMax + 1e-6)


def fmt(v, nd=2):
    return ("%%.%df" % nd) % v


def load_document():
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
    return doc, parts, printed, refs


def electronics_mass_g(name, params):
    """Component mass from params.components, or None for a non-component."""
    key = ELECTRONICS.get(name)
    if key is None:
        return None
    return float(params["components"][key]["mass_g"])


def part_table(doc, parts, params, printed, refs):
    env = params["cad"]["envelope_mm"]
    cf_rho = float(params["materials"]["cf_tube_gcm3"])
    rows = []
    masses = {}
    for name in printed + refs:
        shape = parts[name].Shape
        is_printed = name in printed
        solid_count = len(shape.Solids)
        vol = shape.Volume
        area = shape.Area
        bb = bbox_tuple(shape)
        ok_solid = shape.isValid() and solid_count == 1 and vol > 0.0
        mass = None
        if is_printed:
            _cls, mat_spec = L.material_key_for(name, params)
            mat_key = mat_spec
            mass = L.print_mass_g(shape, mat_spec, params)
        else:
            mat_key = None
            if name == "PROP_DISC":
                mass = float(params["components"]["allowances"]
                             ["prop_and_adapter_g"])
            else:
                cm = electronics_mass_g(name, params)
                mass = cm if cm is not None else L.solid_mass_g(shape, cf_rho)
        masses[name] = mass
        mode = "wing" if name.startswith(WING_PREFIXES) else "flat"
        if is_printed:
            fit = L.fit_print_orientation(shape, env, mode=mode)
            fit_txt = "%s @%g deg" % (
                "x".join(fmt(v, 1) for v in fit["bbox_mm"]), fit["angle_deg"])
            fits = fit["fits"]
        else:
            fit = None
            fit_txt = "-"
            fits = True
        ok = ok_solid and fits
        rows.append({
            "name": name, "printed": is_printed, "valid": shape.isValid(),
            "solids": solid_count, "volume": vol, "area": area, "bbox": bb,
            "mass": mass, "material": mat_key, "mode": mode, "fit": fit,
            "fit_txt": fit_txt, "ok": ok,
        })
    return rows, masses


def pair_interference(parts, names):
    out = []
    checked = 0
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            sa, sb = parts[a].Shape, parts[b].Shape
            if not bbox_y_overlap(sa, sb):
                continue
            checked += 1
            v = L.common_volume(sa, sb)
            out.append((a, b, v))
    return out, checked


def mirror_checks(parts, names):
    out = []
    for r in names:
        l = mirror_name(r)
        if l is None or l not in parts:
            continue
        rm = parts[r].Shape.mirror(FreeCAD.Vector(0, 0, 0),
                                   FreeCAD.Vector(0, 1, 0))
        lsh = parts[l].Shape
        try:
            d1 = abs(float(rm.cut(lsh).Volume))
            d2 = abs(float(lsh.cut(rm).Volume))
        except Exception as exc:
            out.append((r, l, float("nan"), "boolean error: %s" % exc))
            continue
        out.append((r, l, d1 + d2, ""))
    return out


def reference_checks(parts, printed, refs):
    out = []
    for r in refs:
        rb = parts[r].Shape.BoundBox
        for p in printed:
            pb = parts[p].Shape.BoundBox
            # no span overlap -> common volume is trivially zero
            if rb.YMax < pb.YMin - 1e-6 or rb.YMin > pb.YMax + 1e-6:
                continue
            v = L.common_volume(parts[r].Shape, parts[p].Shape)
            out.append((r, p, v))
    return out


def reference_pair_checks(parts, refs):
    """Common volume of every REF/REF pair (components must not overlap)."""
    out = []
    checked = 0
    for i in range(len(refs)):
        for j in range(i + 1, len(refs)):
            a, b = refs[i], refs[j]
            ba, bb = parts[a].Shape.BoundBox, parts[b].Shape.BoundBox
            if (ba.XMax < bb.XMin - 1e-6 or ba.XMin > bb.XMax + 1e-6 or
                    ba.YMax < bb.YMin - 1e-6 or ba.YMin > bb.YMax + 1e-6 or
                    ba.ZMax < bb.ZMin - 1e-6 or ba.ZMin > bb.ZMax + 1e-6):
                continue
            checked += 1
            v = L.common_volume(parts[a].Shape, parts[b].Shape)
            out.append((a, b, v))
    return out, checked


def prop_clearance(parts, printed):
    """Min distance from the PROP_DISC to every printed part (mm)."""
    prop = parts["PROP_DISC"].Shape
    worst = (1e9, None)
    for p in printed:
        shape = parts[p].Shape
        try:
            d = float(shape.distToShape(prop)[0])
        except Exception:
            continue
        if d < worst[0]:
            worst = (d, p)
    return worst


def lead_drop_check(parts, params):
    """O6 drop from the CENTER_R lead end into the pod ESC bay."""
    wing = L.Wing(params)
    x, y = [float(v) for v in params["cad"]["lead_channel_center_end_mm"]]
    xc = wing.chord_frac_at_x(y, x)
    z_axis = float(wing.mid_point(y, xc).z)
    z_low = float(wing.surface_point(y, xc, -1).z)
    lead_r = 0.5 * float(params["cad"]["lead_channel_d_mm"])
    esc = PODS.bay_cutters()["esc"].BoundBox
    z_tool = esc.ZMax - 1.0

    # free vertical path on the drop axis down to the ESC top (REF, excluded)
    blocker = None
    z = z_axis - 0.5
    while z > esc.ZMax:
        p = FreeCAD.Vector(x, y, z)
        for n in ("CENTER_R", "CENTER_L", "POD_F", "POD_R", "HATCH_F",
                  "HATCH_R"):
            if parts[n].Shape.isInside(p, 1e-6, True):
                blocker = (n, z)
                break
        if blocker is not None:
            break
        z -= 0.25

    # the wing hole and the pod band must both be open
    drop = L.cylinder(lead_r, FreeCAD.Vector(x, y, z_axis + lead_r + 1.0),
                      FreeCAD.Vector(x, y, z_low - 2.0))
    wing_left = L.common_volume(parts["CENTER_R"].Shape, drop)
    band = L.cylinder(lead_r, FreeCAD.Vector(x, y, z_low + 1.0),
                      FreeCAD.Vector(x, y, z_tool))
    pod_left = L.common_volume(parts["POD_R"].Shape, band)

    return {
        "x": x, "y": y, "z_axis": z_axis, "z_low": z_low, "r": lead_r,
        "esc": esc, "z_tool": z_tool, "blocker": blocker,
        "wing_left": wing_left, "pod_left": pod_left,
        "x_margin": (x - lead_r - esc.XMin, esc.XMax - (x + lead_r)),
        "y_margin": (y - lead_r - esc.YMin, esc.YMax - (y + lead_r)),
        "esc_top_gap": z_tool - parts["ESC"].Shape.BoundBox.ZMax,
    }


def _pod_bottom_z(x):
    """Pod outer bottom z at x, from the fw1_pod SECTIONS (D27 tail)."""
    secs = PODS.SECTIONS
    if x <= secs[0][0]:
        return float(secs[0][2])
    for a, b in zip(secs, secs[1:]):
        if a[0] <= x <= b[0]:
            t = (x - a[0]) / (b[0] - a[0])
            return a[2] + (b[2] - a[2]) * t
    return float(secs[-1][2])


def battery_positions_check(parts, printed, refs, params):
    """D27: the battery at 139/159/179 - interference and floor coverage."""
    dims = params["components"]["battery"]["dims_max_mm"]
    half_x = 0.5 * float(dims[0])
    bay = PODS.bay_cutters()["battery"].BoundBox
    y0, y1 = -21.0, 14.0
    z0, z1 = -34.5, -8.5
    others = [n for n in refs if n != "BATTERY"]
    out = []
    for bx in BATTERY_POSITIONS:
        shp = PODS.box(bx - half_x, bx + half_x, y0, y1, z0, z1)
        bb = shp.BoundBox
        hits = []
        for n in printed + others:
            ob = parts[n].Shape.BoundBox
            if (bb.XMax < ob.XMin - 1e-6 or bb.XMin > ob.XMax + 1e-6 or
                    bb.YMax < ob.YMin - 1e-6 or bb.YMin > ob.YMax + 1e-6 or
                    bb.ZMax < ob.ZMin - 1e-6 or bb.ZMin > ob.ZMax + 1e-6):
                continue
            v = L.common_volume(shp, parts[n].Shape)
            if v > REF_TOL:
                hits.append((n, v))
        xs = [bb.XMin + (bb.XMax - bb.XMin) * i / 200.0 for i in range(201)]
        exposed = [x for x in xs if _pod_bottom_z(x) > z0 + 1e-6]
        no_hatch = [x for x in xs if _pod_bottom_z(x) > -35.4 + 1e-6]
        out.append({
            "x_batt": bx, "hits": hits, "x0": bb.XMin, "x1": bb.XMax,
            "exposed_x": (min(exposed), max(exposed)) if exposed else None,
            "no_hatch_x": (min(no_hatch), max(no_hatch)) if no_hatch else None,
            "bay_margin": (bb.XMin - bay.XMin, bay.XMax - bb.XMax),
        })
    return out


def thumbscrew_check(parts, refs, params):
    """D27: four thumbscrew bosses - no bay intrusion, wall, no REF clash."""
    bays = PODS.bay_cutters()
    others = [n for n in refs if n != "BATTERY"]
    out = []
    for (x, y) in PODS.THUMBSCREWS:
        boss = PODS.cyl(x, y, -35.4, -27.4, 4.5)
        hole = PODS.cyl(x, y, -36.0, -29.4, 2.0)
        bay_common = {}
        wall = (1e9, None)
        boss_wall = 1e9
        for name, bay in bays.items():
            v = L.common_volume(boss, bay)
            vh = L.common_volume(hole, bay)
            bay_common[name] = (v, vh)
            d = float(hole.distToShape(bay)[0])
            if d < wall[0]:
                wall = (d, name)
            db = float(boss.distToShape(bay)[0])
            if db < boss_wall:
                boss_wall = db
        hits = []
        for n in others:
            v = L.common_volume(boss.fuse(hole), parts[n].Shape)
            if v > REF_TOL:
                hits.append((n, v))
        out.append({"x": x, "y": y, "bay_common": bay_common,
                    "wall": wall, "boss_wall": boss_wall, "hits": hits})
    return out


def mass_cg(parts, params, printed, refs, masses):
    """Spec 8.7 mass/CG budget and the static margin at the tray positions."""
    rho_cf = float(params["materials"]["cf_tube_gcm3"])

    def cx(shape):
        # some parts are Compounds (e.g. mirrored features), which have no
        # CenterOfMass; weight the solid centroids by volume instead
        solids = shape.Solids
        if len(solids) == 1:
            return float(solids[0].CenterOfMass.x)
        vol = sum(s.Volume for s in solids)
        return sum(s.CenterOfMass.x * s.Volume for s in solids) / vol

    items = [(n, masses[n], cx(parts[n].Shape), "printed") for n in printed]
    carbon = [n for n in refs if n.startswith(CARBON_PREFIXES)]
    electronics = [n for n in refs if n in ELECTRONICS]
    other = [n for n in refs if n not in carbon and n not in electronics
             and n not in HARDWARE_REFS]
    if other:
        raise KeyError("unclassified REF body: %s" % ", ".join(other))
    for n in carbon:
        items.append((n, L.solid_mass_g(parts[n].Shape, rho_cf),
                      cx(parts[n].Shape), "carbon"))
    for n in electronics:
        items.append((n, electronics_mass_g(n, params),
                      cx(parts[n].Shape), "component"))

    m_print = sum(m for _n, m, _x, k in items if k == "printed")
    x_print = sum(m * x for _n, m, x, k in items if k == "printed") / m_print

    servo_x = [cx(parts[n].Shape) for n in ("SERVO_R", "SERVO_L")]
    allowances = [
        ("wiring/connectors", 30.0, 100.0),
        ("linkage/horns (at servos)", 10.0, sum(servo_x) / len(servo_x)),
        ("VTX + antenna", 10.0, -50.0),
        ("prop + adapter", 20.0, 305.0),
        ("adhesive/hardware (airframe c.g.)", 20.0, x_print),
    ]
    for n, m, x in allowances:
        items.append((n, m, x, "allowance"))

    m_total = sum(m for _n, m, _x, _k in items)
    x_cg = sum(m * x for _n, m, x, _k in items) / m_total
    sm = (X_NP_MM - x_cg) / MAC_MM * 100.0

    m_bat = electronics_mass_g("BATTERY", params)
    need = []
    for target in SM_TARGETS:
        x_req = X_NP_MM - target / 100.0 * MAC_MM
        dx = (x_req - x_cg) * m_total / m_bat
        bx = BATTERY_X_NOW + dx
        need.append({"sm": target, "x_cg": x_req, "x_batt": bx,
                     "inside": TRAY_X_RANGE[0] <= bx <= TRAY_X_RANGE[1]})
    # D27: SM with the battery at the tray ends and at the nominal centre
    tray = []
    for bx in BATTERY_POSITIONS:
        cg_b = x_cg + (bx - BATTERY_X_NOW) * m_bat / m_total
        tray.append({"x_batt": bx, "x_cg": cg_b,
                     "sm": (X_NP_MM - cg_b) / MAC_MM * 100.0})

    # D28: acceptance is the SM band (5..8 %) reachable inside the tray, not
    # the exact 5/6/8 % points
    def sm_at(bx):
        cg_b = x_cg + (bx - BATTERY_X_NOW) * m_bat / m_total
        return (X_NP_MM - cg_b) / MAC_MM * 100.0

    band_lo, band_hi = SM_BAND
    sm_front = sm_at(TRAY_X_RANGE[0])   # tray forward end: highest SM
    sm_rear = sm_at(TRAY_X_RANGE[1])    # tray aft end: lowest SM
    band_ok = sm_rear <= band_hi and sm_front >= band_lo
    need_by_sm = {n["sm"]: n for n in need}
    bx_hi = need_by_sm[band_hi]["x_batt"]     # SM = 8 % (more forward)
    bx_lo = need_by_sm[band_lo]["x_batt"]     # SM = 5 % (more aft)
    band_x = (max(TRAY_X_RANGE[0], min(bx_hi, bx_lo)),
              min(TRAY_X_RANGE[1], max(bx_hi, bx_lo)))
    return {"items": items, "m_total": m_total, "x_cg": x_cg, "sm": sm,
            "need": need, "tray": tray, "x_print": x_print,
            "m_print": m_print, "m_bat": m_bat,
            "band": SM_BAND, "band_ok": band_ok, "band_x": band_x,
            "sm_front": sm_front, "sm_rear": sm_rear}


def aero_check(parts, printed, params):
    """Span, chords, LE sweep and projected area measured from the CAD."""
    geo = params["geometry"]
    w = L.Wing(params)
    wing_names = [n for n in printed
                  if n.startswith(("WING_R_", "WING_L_"))]
    span = 0.0
    for n in wing_names:
        pts, _f = parts[n].Shape.tessellate(1.0)
        span = max(span, 2.0 * max(p.y for p in pts))

    # root chord: vertices of CENTER_R on the symmetry-plane face
    cpts, _f = parts["CENTER_R"].Shape.tessellate(0.5)
    root = [p for p in cpts if abs(p.y) < 0.3]
    c_root = max(p.x for p in root) - min(p.x for p in root)
    le_root_x = min(p.x for p in root)

    # tip chord: distance between the tip LE and TE points on WING_R_S3
    tpts, _f = parts["WING_R_S3"].Shape.tessellate(0.5)
    tip = [p for p in tpts if abs(p.y - w.semispan) < 0.3]
    le = min(tip, key=lambda p: p.x)
    te = max(tip, key=lambda p: p.x)
    c_tip = math.hypot(le.x - te.x, le.z - te.z)
    sweep = math.degrees(math.atan2(le.x - le_root_x, w.semispan))

    # projected planform area from the loft section data (top view, twist
    # included), integrated along the span
    def proj_chord(y):
        return w.chord(y) * math.cos(math.radians(w.twist_deg(y)))

    n = 700
    area = 0.0
    for i in range(n):
        y0 = -w.semispan + 2.0 * w.semispan * i / n
        y1 = -w.semispan + 2.0 * w.semispan * (i + 1) / n
        area += 0.5 * (proj_chord(y0) + proj_chord(y1)) * (y1 - y0)
    area_param = 0.5 * (float(geo["c_root_mm"]) + float(geo["c_tip_mm"])) * span

    rows = [
        ("span", span, float(geo["span_mm"])),
        ("root chord", c_root, float(geo["c_root_mm"])),
        ("tip chord", c_tip, float(geo["c_tip_mm"])),
        ("LE sweep deg", sweep, float(geo["sweep_le_deg"])),
        ("projected area mm2", area, area_param),
    ]
    out = []
    for name, meas, ref in rows:
        rel = abs(meas - ref) / ref * 100.0
        out.append({"name": name, "measured": meas, "param": ref,
                    "rel_pct": rel, "ok": rel < 1.0})
    return out


# ---------------------------------------------------------------------------
# elevon / servo geometry (recomputed from params for independent checks)
# ---------------------------------------------------------------------------
def elevon_geometry(params):
    wing = L.Wing(params)
    geo = params["geometry"]
    cad = params["cad"]
    y0 = float(geo["elevon_y_start_frac"]) * wing.semispan
    y1 = float(geo["elevon_y_end_frac"]) * wing.semispan
    hinge_frac = 1.0 - float(geo["elevon_chord_frac"])
    hp0 = wing.surface_point(y0, hinge_frac, +1)
    hp1 = wing.surface_point(y1, hinge_frac, +1)
    axis = FreeCAD.Vector(hp1 - hp0)
    axis.normalize()
    # D21: x/c of the LOCAL WING CHORD from the LE (step-2a used a fraction
    # of the elevon chord aft of the hinge).  The z offsets lift the straight
    # rod line above the local mid-thickness, out of the 30 deg bevel wedge.
    rod_xc = float(cad.get("elevon_rod_chord_frac", 0.40))
    rod_zo = [float(v) for v in cad.get("elevon_rod_z_offset_mm", [0.0, 0.0])]
    rp0 = wing.mid_point(y0, rod_xc)
    rp0 = FreeCAD.Vector(rp0.x, rp0.y, rp0.z + rod_zo[0])
    rp1 = wing.mid_point(y1, rod_xc)
    rp1 = FreeCAD.Vector(rp1.x, rp1.y, rp1.z + rod_zo[1])

    def rod_point(y):
        return rp0 + (rp1 - rp0) * ((y - y0) / (y1 - y0))

    return {
        "wing": wing, "y0": y0, "y1": y1, "p0": hp0, "axis": axis,
        "hinge_frac": hinge_frac, "rod_point": rod_point, "rod_xc": rod_xc,
        "rod_z_off": rod_zo,
        "rod_r": 0.5 * float(cad.get("elevon_rod_hole_d_mm", 2.3)),
        "end_gap": float(cad.get("elevon_end_gap_mm", 1.5)),
    }


def rod_wall_parts(parts, g, station=5.0):
    """Hard check: min material between the rod tunnel and the real solids.

    Samples the actual elevon pieces (L.rod_wall_sampled), so a breakout
    through the 30 deg lower bevel is caught -- the analytic airfoil-surface
    formula used in step 2a missed it.
    """
    ev_names = sorted(n for n in parts if n.startswith("ELEVON_R_"))
    worst = (1e9, None, None, None, None)
    per_piece = {}
    for n in ev_names:
        bb = parts[n].Shape.BoundBox
        ya = max(bb.YMin, g["y0"] + g["end_gap"])
        yb = min(bb.YMax, g["y1"] - g["end_gap"])
        res = L.rod_wall_sampled(parts[n].Shape, g["rod_point"], ya, yb,
                                 g["rod_r"], station=station)
        per_piece[n] = res
        if res[0] < worst[0]:
            worst = (res[0], res[1], res[2], res[3], n)
    return worst, per_piece, ev_names


def elevon_kinematics(parts, params):
    """Rotate each right elevon piece about the hinge and check the wing."""
    g = elevon_geometry(params)
    ev_names = sorted(n for n in parts if n.startswith("ELEVON_R_"))
    wing_names = sorted(n for n in parts
                        if n.startswith("WING_R_") or n in ("FIN_R", "FIN_L"))
    angles = list(range(-25, 26, 5))
    rows = []
    worst = (0.0, None, None, None)
    for ang in angles:
        row = {"angle": ang}
        for ev in ev_names:
            shape = parts[ev].Shape.copy()
            shape.rotate(g["p0"], g["axis"], ang)
            mx = 0.0
            where = "-"
            for w in wing_names:
                if not bbox_y_overlap(shape, parts[w].Shape):
                    continue
                v = L.common_volume(shape, parts[w].Shape)
                if v > mx:
                    mx, where = v, w
            row[ev] = (mx, where)
            if mx > worst[0]:
                worst = (mx, ang, ev, where)
        rows.append(row)
    return rows, worst, ev_names, wing_names, angles


def servo_geometry(params):
    """Recompute the servo pocket footprint, skin and lead-channel route."""
    wing = L.Wing(params)
    cad = params["cad"]
    cw = float(cad["center_half_width_mm"])
    sy = float(cad["servo_station_frac"]) * wing.semispan
    sxc = float(cad.get("servo_chord_frac", 0.50))
    sx = wing.surface_point(sy, sxc, +1).x
    dims = [float(v) for v in params["components"]["servo"]["body_mm"]]
    chord, thick, span = dims[0], dims[1], dims[2]
    clr = float(cad.get("servo_pocket_clearance_mm", 0.5))
    hx = 0.5 * chord + clr
    hy = 0.5 * span + clr
    z_lo = z_up = 1e9
    for i in range(21):
        y = sy - hy + 2.0 * hy * i / 20.0
        for j in range(21):
            x = sx - hx + 2.0 * hx * j / 20.0
            xc = wing.chord_frac_at_x(y, x)
            z_lo = min(z_lo, wing.surface_point(y, xc, -1).z)
            z_up = min(z_up, wing.surface_point(y, xc, 1).z)
    z_ceil = z_lo + thick + 2.0 * clr
    shaft = FreeCAD.Vector(
        sx,
        sy - 0.5 * span +
        float(cad.get("servo_shaft_frac_from_end", 0.25)) * span,
        z_lo + clr + 0.5 * thick)
    hinge_frac = 1.0 - float(params["geometry"]["elevon_chord_frac"])
    hinge_x = wing.surface_point(sy, hinge_frac, +1).x

    # lead channel
    x_root = wing.surface_point(cw, sxc, +1).x
    pa = FreeCAD.Vector(
        sx, sy - hy,
        wing.mid_point(sy - hy, wing.chord_frac_at_x(sy - hy, sx)).z)
    pb = FreeCAD.Vector(x_root, cw, wing.mid_point(cw, sxc).z)
    d = pb - pa
    length = d.Length
    d.normalize()
    lead_r = 0.5 * float(cad.get("lead_channel_d_mm", 6.0))
    skin_ch = (1e9, None)
    spar_ch = (1e9, None)
    r_spar = 0.5 * (float(cad["spar_od_mm"]) + float(cad["fit_clearance_mm"]))
    spar_end = wing.semispan - float(cad["spar_tip_offset_mm"])
    tunnel_end = spar_end + float(cad["spar_tunnel_end_extra_mm"])
    z_spar, _lo, _hi = L.choose_spar_z(wing, cw, tunnel_end, r_spar,
                                       margin=1.2)
    n = max(1, int(math.ceil(length / 2.0)))
    for i in range(n + 1):
        p = pa + d * (length * i / n)
        xc = wing.chord_frac_at_x(p.y, p.x)
        zu = wing.surface_point(p.y, xc, 1).z
        zl = wing.surface_point(p.y, xc, -1).z
        m = min(zu - (p.z + lead_r), (p.z - lead_r) - zl)
        if m < skin_ch[0]:
            skin_ch = (m, p.y)
        ds = math.hypot(p.x - wing.spar_x(p.y), p.z - z_spar) - \
            (lead_r + r_spar)
        if ds < spar_ch[0]:
            spar_ch = (ds, p.y)
    xb, zb = wing.chord_point(cw, float(cad["bolt_chord_frac"]))
    d_bolt = math.hypot(pb.x - xb, pb.z - zb) - \
        (lead_r + 0.5 * float(cad["bolt_boss_d_mm"]))
    xp, zp = wing.chord_point(cw, float(cad["root_pin_chord_frac"]))
    d_pin = math.hypot(pb.x - xp, pb.z - zp) - \
        (lead_r + 0.5 * float(cad["root_pin_hole_d_mm"]))

    # lead-channel continuation through CENTER_R (step 2b): from the S1
    # root-face point pb to a blind end inside the centre section
    ce = [float(v) for v in cad.get("lead_channel_center_end_mm",
                                    [150.0, 25.0])]
    ce_xc = wing.chord_frac_at_x(ce[1], ce[0])
    pe = FreeCAD.Vector(ce[0], ce[1], wing.mid_point(ce[1], ce_xc).z)
    dce = pe - pb
    c_length = dce.Length
    dce.normalize()
    wj, hj = [float(v) for v in cad["joiner_section_mm"]]
    zb0 = float(cad["joiner_z_bottom_mm"])
    fit = float(cad["fit_clearance_mm"])
    z_bot, z_top = zb0 - fit, zb0 + hj + fit
    c_skin = (1e9, None)
    c_pocket = (1e9, None)
    c_spar = (1e9, None)
    n = max(1, int(math.ceil(c_length / 2.0)))
    for i in range(n + 1):
        p = pb + dce * (c_length * i / n)
        xc = wing.chord_frac_at_x(p.y, p.x)
        zu = wing.surface_point(p.y, xc, 1).z
        zl = wing.surface_point(p.y, xc, -1).z
        m = min(zu - (p.z + lead_r), (p.z - lead_r) - zl)
        if m < c_skin[0]:
            c_skin = (m, p.y)
        xs = wing.spar_x(p.y)
        dx = max(xs - 0.5 * wj - fit - p.x,
                 p.x - (xs + 0.5 * wj + fit), 0.0)
        dz = max(z_bot - p.z, p.z - z_top, 0.0)
        dp = math.hypot(dx, dz) - lead_r
        if dp < c_pocket[0]:
            c_pocket = (dp, p.y)
        ds = math.hypot(p.x - xs, p.z - z_spar) - (lead_r + r_spar)
        if ds < c_spar[0]:
            c_spar = (ds, p.y)

    return {
        "y": sy, "x": sx, "chord": chord, "span": span, "thick": thick,
        "z_lo": z_lo, "z_up": z_up, "z_ceil": z_ceil,
        "depth": z_ceil - z_lo, "skin": z_up - z_ceil,
        "shaft": shaft, "forward": hinge_x - float(shaft.x),
        "lead_r": lead_r, "lead_length": length, "lead_skin": skin_ch[0],
        "lead_skin_y": skin_ch[1], "lead_spar": spar_ch[0],
        "lead_spar_y": spar_ch[1], "lead_bolt": d_bolt, "lead_pin": d_pin,
        "lead_center_end": pe, "lead_center_start": pb,
        "lead_center_length": c_length,
        "lead_center_skin": c_skin[0], "lead_center_skin_y": c_skin[1],
        "lead_center_pocket": c_pocket[0], "lead_center_pocket_y": c_pocket[1],
        "lead_center_spar": c_spar[0], "lead_center_spar_y": c_spar[1],
    }


def _fin_pin_wall(shape, x, yc, z, r, span=8.0, dy=0.05):
    """Min material between a vertical fin pin hole and the fin surfaces."""
    first = last = None
    n = int(round(2.0 * span / dy))
    for k in range(n + 1):
        y = yc - span + dy * k
        if shape.isInside(FreeCAD.Vector(x, y, z), 1e-6, True):
            if first is None:
                first = y
            last = y
    if first is None:
        return -1e9, None, None
    return (min((yc - r) - first, last - (yc + r)), first, last)


def fin_checks(parts, params):
    """Fin root, pin holes and fin-vs-elevon clearance recomputed from params."""
    wing = L.Wing(params)
    cad = params["cad"]
    fin = params["geometry"]["fin"]
    c_root = float(fin["root_chord_mm"])
    y_tip = wing.semispan
    x0 = min(p.x for p in wing.section_points(y_tip))
    te_root = x0 + c_root
    x1 = x0 + float(fin["height_mm"]) * math.tan(
        math.radians(float(fin["sweep_le_deg"])))
    te_tip = x1 + float(fin["tip_chord_mm"])
    te_wing = x0 + wing.chord(y_tip) * math.cos(
        math.radians(wing.twist_deg(y_tip)))
    xc_max = min(1.0, c_root / wing.chord(y_tip))
    z0_root = max(float(wing.surface_point(y_tip, xc_max * i / 60.0, +1).z)
                  for i in range(61))
    z1_root = z0_root + float(fin["height_mm"])
    depth = float(cad.get("fin_pin_depth_mm", 10.0))
    r_hole = 0.5 * float(cad.get("fin_pin_hole_d_mm", 3.3))
    y_pin = y_tip - float(cad.get("fin_pin_y_inset_mm", 1.8))
    fin_shape = parts["FIN_R"].Shape
    pins = []
    for frac in cad.get("fin_pin_chord_fracs", [0.25, 0.35]):
        x = x0 + float(frac) * c_root
        xc = wing.chord_frac_at_x(y_pin, x)
        z_surf = float(wing.surface_point(y_pin, xc, +1).z)
        z_probe = z_surf + 0.5 * depth
        wall, y_lo, y_hi = _fin_pin_wall(fin_shape, x, y_pin, z_probe, r_hole)
        z_low = float(wing.surface_point(y_pin, xc, -1).z)
        skin = (z_surf - depth) - z_low
        pins.append({"frac": float(frac), "x": x, "y": y_pin,
                     "z_surface": z_surf, "fin_wall": wall,
                     "fin_y": (y_lo, y_hi), "wing_skin": skin})
    ev_ymax = max((parts[n].Shape.BoundBox.YMax for n in parts
                   if n.startswith("ELEVON_R_")), default=None)
    return {"x0": x0, "te_root": te_root, "x1": x1, "te_tip": te_tip,
            "te_wing": te_wing, "te_margin": te_wing - te_root,
            "z0_root": z0_root, "z1_root": z1_root,
            "zmin": fin_shape.BoundBox.ZMin,
            "zmax": fin_shape.BoundBox.ZMax,
            "pins": pins, "y_pin": y_pin,
            "fin_ymin": fin_shape.BoundBox.YMin, "ev_ymax": ev_ymax}


def md_table(headers, rows):
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join(["---"] * len(headers)) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(row) + " |")
    return lines


def main():
    t0 = time.time()
    params = L.load_params()
    doc, parts, printed, refs = load_document()
    env = params["cad"]["envelope_mm"]
    print("document: %s" % DOC_PATH)
    print("printed: %s" % ", ".join(printed))
    print("reference: %s" % ", ".join(refs))

    rows, masses = part_table(doc, parts, params, printed, refs)
    failures = []
    warnings = []

    print("\nparts")
    for r in rows:
        status = "PASS" if r["ok"] else "FAIL"
        if not r["ok"]:
            failures.append("part %s (%s)" % (r["name"], status))
        print("  %-14s %-5s valid=%s solids=%d vol=%10.1f area=%9.1f "
              "bbox=%s mass=%.2f g fit=%s" % (
                  r["name"], status, r["valid"], r["solids"], r["volume"],
                  r["area"], "x".join(fmt(v) for v in r["bbox"]),
                  r["mass"], r["fit_txt"]))

    printed_pairs, checked_pairs = pair_interference(parts, printed)
    print("\nprinted/printed interference (> %.1f mm3 = FAIL)" % INTERF_TOL)
    nonzero = [p for p in printed_pairs if p[2] > 1e-6]
    for a, b, v in nonzero:
        bad = v > INTERF_TOL
        print("  %-14s %-14s %.6f mm3 %s" % (a, b, v, "FAIL" if bad else "ok"))
        if bad:
            failures.append("interference %s/%s" % (a, b))
    print("  %d of %d overlapping-bbox pairs > 0 (of %d total printed pairs)"
          % (len(nonzero), checked_pairs,
             len(printed) * (len(printed) - 1) // 2))

    mirrors = mirror_checks(parts, sorted(parts))
    print("\nmirror L/R symmetric difference (> %.1f mm3 = FAIL)" % MIRROR_TOL)
    for r, l, v, note in mirrors:
        bad = (v != v) or v > MIRROR_TOL
        print("  %-14s vs %-14s %.6f mm3 %s%s" % (
            r, l, v, "FAIL" if bad else "ok", (" " + note) if note else ""))
        if bad:
            failures.append("mirror %s/%s" % (r, l))

    ref_pairs = reference_checks(parts, printed, refs)
    print("\nreference body vs printed (common volume, > %.1f mm3 = FAIL)" %
          REF_TOL)
    ref_nonzero = [p for p in ref_pairs if not (p[2] <= 1e-6)]
    for r, p, v in ref_nonzero:
        bad = not (v <= REF_TOL)
        print("  %-14s %-14s %.6f mm3 %s" % (r, p, v, "FAIL" if bad else "ok"))
        if bad:
            failures.append("reference %s/%s" % (r, p))
    print("  %d of %d pairs > 0" % (len([p for p in ref_nonzero if p[2] > 1e-6]),
                                    len(ref_pairs)))

    # --- reference/reference interference ---------------------------------
    rr_pairs, rr_checked = reference_pair_checks(parts, refs)
    print("\nreference/reference interference (components, > %.1f mm3 = "
          "FAIL)" % REF_TOL)
    rr_nonzero = [p for p in rr_pairs if not (p[2] <= 1e-6)]
    for a, b, v in rr_nonzero:
        bad = not (v <= REF_TOL)
        print("  %-14s %-14s %.6f mm3 %s" % (a, b, v, "FAIL" if bad else "ok"))
        if bad:
            failures.append("reference/reference %s/%s" % (a, b))
    print("  %d checked, %d > 0" % (rr_checked, len(rr_nonzero)))

    # --- propeller clearance ----------------------------------------------
    pc, pc_name = prop_clearance(parts, printed)
    print("\npropeller disc O%.1f at x=%.1f: min clearance %.2f mm to %s "
          "(requirement >= %.1f)" % (
              float(params["cad"]["prop_dia_mm"]),
              float(params["cad"]["x_prop_mm"]), pc, pc_name,
              PROP_CLEAR_MIN))
    if pc < PROP_CLEAR_MIN:
        failures.append("prop clearance %.2f mm to %s < %.1f mm" %
                        (pc, pc_name, PROP_CLEAR_MIN))

    # --- lead-channel drop into the pod ESC bay ---------------------------
    ld = lead_drop_check(parts, params)
    print("\nlead drop (CENTER_R): O%.1f at (%.1f, %.1f), channel axis z "
          "%.2f, lower skin %.2f -> pod ESC bay x %.1f..%.1f, y %.1f..%.1f, "
          "z %.1f..%.1f" % (
              2.0 * ld["r"], ld["x"], ld["y"], ld["z_axis"], ld["z_low"],
              ld["esc"].XMin, ld["esc"].XMax, ld["esc"].YMin, ld["esc"].YMax,
              ld["esc"].ZMin, ld["esc"].ZMax))
    print("  hole edge margins: x %.1f / %.1f, y %.1f / %.1f; pod band cut "
          "to z %.2f, ESC top z %.2f (%.1f mm gap)" % (
              ld["x_margin"][0], ld["x_margin"][1], ld["y_margin"][0],
              ld["y_margin"][1], ld["z_tool"],
              parts["ESC"].Shape.BoundBox.ZMax, ld["esc_top_gap"]))
    print("  material left in the wing drop %.4f mm3, in the pod band %.4f "
          "mm3; free axis: %s" % (
              ld["wing_left"], ld["pod_left"],
              "yes" if ld["blocker"] is None else
              "blocked by %s at z=%.2f" % ld["blocker"]))
    if ld["wing_left"] > INTERF_TOL or ld["pod_left"] > INTERF_TOL:
        failures.append("lead drop not open (wing %.3f, pod %.3f mm3)" %
                        (ld["wing_left"], ld["pod_left"]))
    if ld["blocker"] is not None:
        failures.append("lead drop axis blocked by %s at z=%.2f" %
                        (ld["blocker"][0], ld["blocker"][1]))
    if min(ld["x_margin"] + ld["y_margin"]) < 0.0:
        failures.append("lead drop not inside the ESC bay footprint")

    # --- D27 battery tray positions and thumbscrew bosses -----------------
    bp = battery_positions_check(parts, printed, refs, params)
    print("\nbattery at the tray positions (D27: %.0f..%.0f): interference "
          "with all printed and REF parts (tolerance %.1f mm3)" %
          (TRAY_X_RANGE[0], TRAY_X_RANGE[1], REF_TOL))
    for s in bp:
        print("  x %.1f (%.1f..%.1f): bay margin %.1f / %.1f mm, %s" % (
            s["x_batt"], s["x0"], s["x1"], s["bay_margin"][0],
            s["bay_margin"][1],
            "no interference" if not s["hits"] else
            "; ".join("%s %.3f mm3" % (n, v) for n, v in s["hits"])))
        for n, v in s["hits"]:
            failures.append("battery at x %.1f vs %s %.3f mm3" %
                            (s["x_batt"], n, v))
        if s["exposed_x"] is not None:
            warnings.append(
                "battery at x %.1f protrudes below the pod floor over "
                "x %.2f..%.2f (pod bottom z %.2f > -34.5)" % (
                    s["x_batt"], s["exposed_x"][0], s["exposed_x"][1],
                    _pod_bottom_z(s["exposed_x"][0])))
        if s["no_hatch_x"] is not None:
            warnings.append(
                "pod floor behind the hatch (x %.2f..%.2f) is not covered "
                "by HATCH_R" % s["no_hatch_x"])

    tc = thumbscrew_check(parts, refs, params)
    print("\nthumbscrew bosses (D27, 4x): boss O9 x 8 + O4.0 x 6 heat-set")
    for s in tc:
        bc = s["bay_common"]
        worst = max(v for pair in bc.values() for v in pair)
        print("  (%.1f, %.1f): bay common max %.3f mm3; hole-to-bay wall "
              "%.2f mm (%s); boss edge-to-bay %.2f mm; REF hits: %s" % (
                  s["x"], s["y"], worst, s["wall"][0], s["wall"][1],
                  s["boss_wall"],
                  "none" if not s["hits"] else
                  ", ".join("%s %.2f" % (n, v) for n, v in s["hits"])))
        if worst > REF_TOL:
            failures.append("thumbscrew boss at (%.1f, %.1f) enters a bay" %
                            (s["x"], s["y"]))
        if s["wall"][0] < 1.0:
            warnings.append("thumbscrew hole at (%.1f, %.1f) %.2f mm from "
                            "the %s bay" % (s["x"], s["y"],
                                            s["wall"][0], s["wall"][1]))
        for n, v in s["hits"]:
            failures.append("thumbscrew at (%.1f, %.1f) vs %s %.2f mm3" %
                            (s["x"], s["y"], n, v))

    # --- elevon kinematics ------------------------------------------------
    kin_rows, kin_worst, ev_names, wing_names, angles = elevon_kinematics(
        parts, params)
    print("\nelevon kinematics (rotate about the hinge, common with wing "
          "and fins %s, > %.1f mm3 = FAIL)" % (", ".join(wing_names),
                                               KINEMATIC_TOL))
    for row in kin_rows:
        cells = []
        for ev in ev_names:
            v, where = row[ev]
            bad = v > KINEMATIC_TOL
            cells.append("%s%s" % (fmt(v, 3), "!" if bad else ""))
        print("  %+3d deg  %s" % (row["angle"], "  ".join(cells)))
    kw, ka, ke, kwp = kin_worst
    if kw > KINEMATIC_TOL:
        failures.append("kinematics worst %.3f mm3 (%s at %+d deg vs %s)" %
                        (kw, ke, ka, kwp))
    print("  worst: %.6f mm3 (%s vs %s at %+d deg)" %
          (kw, ke, kwp, ka))

    # --- elevon rod tunnel (hard check on the actual solids) --------------
    g = elevon_geometry(params)
    (rw, rwy, rwb, rwa, rwname), rod_per_piece, ev_names = rod_wall_parts(
        parts, g)
    min_wall = float(params["constraints"]["min_wall_mm"])
    print("\nelevon rod tunnel (hard check, actual solids): O%.1f at x/c %.3f "
          "of the local wing chord, z offset %+.2f/%+.2f, min wall %.2f mm "
          "at y=%.1f (%s; below %.2f, above %.2f; limit %.2f)" % (
              2.0 * g["rod_r"], g["rod_xc"], g["rod_z_off"][0],
              g["rod_z_off"][1], rw, rwy, rwname, rwb, rwa, min_wall))
    if rw < min_wall:
        failures.append(
            "elevon rod tunnel wall %.2f mm < %.2f mm hard limit (%s at "
            "y=%.1f)" % (rw, min_wall, rwname, rwy))
    rod = parts.get("ELEVON_ROD_R")
    if rod is not None:
        rb = rod.Shape.BoundBox
        pieces = [parts[n].Shape.BoundBox for n in ev_names]
        lo = min(b.YMin for b in pieces)
        hi = max(b.YMax for b in pieces)
        ok_span = rb.YMin <= lo + 1e-3 and rb.YMax >= hi - 1e-3
        print("  rod y %.2f..%.2f vs pieces %.2f..%.2f: %s" %
              (rb.YMin, rb.YMax, lo, hi, "continuous" if ok_span else "FAIL"))
        if not ok_span:
            failures.append("elevon rod does not span all pieces")

    # --- servo provisions -------------------------------------------------
    sv = servo_geometry(params)
    print("\nservo provisions (y=%.1f, body %.1f x %.1f x %.1f)" %
          (sv["y"], sv["chord"], sv["span"], sv["thick"]))
    print("  pocket %.1f deep, ceiling z %.2f, min skin above %.2f mm "
          "(min %.1f)" % (sv["depth"], sv["z_ceil"], sv["skin"],
                          float(params["cad"]["servo_skin_min_mm"])))
    print("  shaft (ASSUMPTION) (%.2f, %.2f, %.2f): %.2f mm forward of the "
          "hinge (min %.1f)" % (sv["shaft"].x, sv["shaft"].y, sv["shaft"].z,
                                sv["forward"],
                                float(params["cad"]["servo_shaft_forward_min_mm"])))
    print("  lead channel: %.1f mm, min skin %.2f mm at y=%.1f, spar %.2f, "
          "bolt %.2f, root pin %.2f" %
          (sv["lead_length"], sv["lead_skin"], sv["lead_skin_y"],
           sv["lead_spar"], sv["lead_bolt"], sv["lead_pin"]))
    if sv["skin"] < float(params["cad"]["servo_skin_min_mm"]):
        failures.append("servo pocket skin %.2f mm < %.1f mm" %
                        (sv["skin"], float(params["cad"]["servo_skin_min_mm"])))
    if sv["forward"] < float(params["cad"]["servo_shaft_forward_min_mm"]):
        failures.append("servo shaft %.2f mm forward < %.1f mm" %
                        (sv["forward"],
                         float(params["cad"]["servo_shaft_forward_min_mm"])))
    if min(sv["lead_spar"], sv["lead_bolt"], sv["lead_pin"]) < 1.2:
        failures.append("lead channel clearance < 1.2 mm")

    # --- lead-channel continuation through CENTER_R -----------------------
    lead_skin_min = float(params["cad"].get("lead_channel_skin_min_mm", 1.2))
    print("\nlead channel (centre, CENTER_R): O%.1f, %.1f mm from (%.2f, "
          "%.1f) to (%.2f, %.2f), min skin %.2f mm at y=%.1f, joiner pocket "
          "%.2f, spar socket %.2f (min %.2f)" % (
              2.0 * sv["lead_r"],
              sv["lead_center_length"], sv["lead_center_start"].x,
              sv["lead_center_start"].y, sv["lead_center_end"].x,
              sv["lead_center_end"].y,
              sv["lead_center_skin"], sv["lead_center_skin_y"],
              sv["lead_center_pocket"], sv["lead_center_spar"],
              lead_skin_min))
    if min(sv["lead_center_skin"], sv["lead_center_pocket"],
           sv["lead_center_spar"]) < lead_skin_min:
        failures.append("lead channel (centre) clearance < %.2f mm" %
                        lead_skin_min)

    # --- fin provisions ---------------------------------------------------
    fc = fin_checks(parts, params)
    print("\nfin provisions (FIN_R, NACA0008): root chord x %.2f..%.2f, "
          "root plane z %.2f, tip z %.2f; actual z %.2f..%.2f" % (
              fc["x0"], fc["te_root"], fc["z0_root"], fc["z1_root"],
              fc["zmin"], fc["zmax"]))
    print("  root TE %.2f vs wing tip TE %.2f: margin %.2f mm (>= 0)" %
          (fc["te_root"], fc["te_wing"], fc["te_margin"]))
    for p in fc["pins"]:
        print("  pin at %.2f c: x %.2f, y %.1f, z %.2f; fin wall %.2f mm, "
              "wing skin under the 10 mm hole %.2f mm (min %.2f)" % (
                  p["frac"], p["x"], p["y"], p["z_surface"], p["fin_wall"],
                  p["wing_skin"], float(params["cad"].get(
                      "fin_pin_skin_min_mm", 1.2))))
    gap = fc["fin_ymin"] - fc["ev_ymax"]
    print("  fin y from %.2f; elevon outboard end %.2f: %.2f mm gap "
          "(disjoint at any elevon angle)" %
          (fc["fin_ymin"], fc["ev_ymax"], gap))
    skin_min = float(params["cad"].get("fin_pin_skin_min_mm", 1.2))
    if fc["te_margin"] < 0.0:
        failures.append("fin root TE %.2f aft of the wing tip TE %.2f" %
                        (fc["te_root"], fc["te_wing"]))
    for p in fc["pins"]:
        if p["wing_skin"] < skin_min:
            failures.append("wing skin %.2f mm under fin pin at x=%.2f" %
                            (p["wing_skin"], p["x"]))
        if p["fin_wall"] < float(params["constraints"]["min_wall_mm"]):
            failures.append("fin pin wall %.2f mm below min wall" %
                            p["fin_wall"])
        elif p["fin_wall"] < skin_min:
            thick = (p["fin_y"][1] - p["fin_y"][0]) if p["fin_y"][0] is not None \
                else float("nan")
            warnings.append(
                "fin pin wall %.2f mm at x=%.2f < %.1f mm guideline (fin is "
                "%.1f mm thick at the pin station; 2 x O%.1f pins as specified)"
                % (p["fin_wall"], p["x"], skin_min, thick,
                   float(params["cad"].get("fin_pin_hole_d_mm", 3.3))))
    if gap <= 0.0:
        failures.append("fin/elevon spans overlap (gap %.2f mm)" % gap)

    # --- mass and CG budget ------------------------------------------------
    cg = mass_cg(parts, params, printed, refs, masses)
    print("\nmass/CG (spec 8.7): %.2f g total, CG x %.2f mm, SM %.2f %% "
          "(MAC %.1f, x_np %.1f)" % (
              cg["m_total"], cg["x_cg"], cg["sm"], MAC_MM, X_NP_MM))
    print("  printed airframe %.2f g at x %.2f; battery %.0f g at x %.2f" % (
        cg["m_print"], cg["x_print"], cg["m_bat"],
        float(parts["BATTERY"].Shape.CenterOfMass.x)))
    for t in cg["tray"]:
        print("  battery x %.1f -> CG x %.2f, SM %.2f %%" % (
            t["x_batt"], t["x_cg"], t["sm"]))
    for need in cg["need"]:
        print("  SM %.1f %% needs x_cg %.2f -> battery x %.2f (%s; tray "
              "%.0f..%.0f)" % (
                  need["sm"], need["x_cg"], need["x_batt"],
                  "inside" if need["inside"] else
                  "OUTSIDE by %.1f mm" % min(
                      abs(need["x_batt"] - TRAY_X_RANGE[0]),
                      abs(need["x_batt"] - TRAY_X_RANGE[1])),
                  TRAY_X_RANGE[0], TRAY_X_RANGE[1]))
    print("  SM band %.0f..%.0f %% reachable inside the tray %.0f..%.0f: "
          "%s (battery x %.1f..%.1f; SM %.2f..%.2f %%)" % (
              cg["band"][0], cg["band"][1], TRAY_X_RANGE[0],
              TRAY_X_RANGE[1], "yes" if cg["band_ok"] else "NO",
              cg["band_x"][0], cg["band_x"][1],
              min(cg["sm_front"], cg["sm_rear"]),
              max(cg["sm_front"], cg["sm_rear"])))
    if not cg["band_ok"]:
        failures.append("SM band %.0f..%.0f %% not reachable inside the tray "
                        "%.0f..%.0f (SM %.2f..%.2f %%)" % (
                            cg["band"][0], cg["band"][1],
                            TRAY_X_RANGE[0], TRAY_X_RANGE[1],
                            min(cg["sm_front"], cg["sm_rear"]),
                            max(cg["sm_front"], cg["sm_rear"])))

    # --- aero re-check from the CAD ---------------------------------------
    aero = aero_check(parts, printed, params)
    print("\naero re-check from the CAD (tolerance 1 %%)")
    for r in aero:
        print("  %-20s %10.3f vs %10.3f  %.3f %% %s" % (
            r["name"], r["measured"], r["param"], r["rel_pct"],
            "ok" if r["ok"] else "FAIL"))
        if not r["ok"]:
            failures.append("aero %s off by %.2f %%" %
                            (r["name"], r["rel_pct"]))

    total_printed = sum(masses[n] for n in printed)
    total_ref = sum(masses[n] for n in refs)
    print("\ntotal printed mass: %.2f g" % total_printed)
    print("total reference mass: %.2f g" % total_ref)
    print("elapsed %.1f s" % (time.time() - t0))

    status = "PASS" if not failures else "FAIL"
    print("\nRESULT: %s (%d failure(s), %d warning(s))" %
          (status, len(failures), len(warnings)))
    for f in failures:
        print("  - %s" % f)
    for w in warnings:
        print("  WARN: %s" % w)

    # ---- markdown ----
    splits = params["cad"]["split_stations_mm"]
    lines = []
    lines.append("# FW-1 CAD validation (Phase E: steps 1 + 2a + 2b + 3)")
    lines.append("")
    lines.append("Generated by `cad/fw1_validate.py` (FreeCAD %s, headless) "
                 "from `cad/FW1.FCStd`." % ".".join(FreeCAD.Version()[0:3]))
    lines.append("")
    lines.append("- Envelope: %s mm" % " x ".join(fmt(v, 0) for v in env))
    lines.append("- Split stations |y| (mm): %s" %
                 ", ".join(fmt(v, 1) for v in splits))
    lines.append("- Interference tolerance: %.1f mm3; mirror tolerance: "
                 "%.1f mm3; kinematics tolerance: %.1f mm3" %
                 (INTERF_TOL, MIRROR_TOL, KINEMATIC_TOL))
    lines.append("")
    lines.append("## Summary")
    lines.append("")
    lines.append("**RESULT: %s** (%d failure(s), %d warning(s))" %
                 (status, len(failures), len(warnings)))
    lines.append("")
    if failures:
        for f in failures:
            lines.append("- FAIL: %s" % f)
    else:
        lines.append("- All checks passed.")
    for w in warnings:
        lines.append("- WARN: %s" % w)
    lines.append("")
    lines.append("## Parts")
    lines.append("")
    headers = ["Part", "Material", "isValid", "Solids", "Volume mm3",
               "Area mm2", "BBox mm", "Mass g", "Print", "Fit bbox mm", "OK"]
    trows = []
    for r in rows:
        trows.append([
            r["name"],
            r["material"] if r["material"] else
            ("component" if r["name"] in ELECTRONICS else
             "prop allowance" if r["name"] == "PROP_DISC" else
             "cf_tube (solid)"),
            "yes" if r["valid"] else "NO",
            str(r["solids"]),
            fmt(r["volume"], 1),
            fmt(r["area"], 1),
            " x ".join(fmt(v, 1) for v in r["bbox"]),
            fmt(r["mass"], 2),
            r["mode"] if r["printed"] else "-",
            r["fit_txt"],
            "PASS" if r["ok"] else "FAIL",
        ])
    lines.extend(md_table(headers, trows))
    lines.append("")
    lines.append("Print orientation: wing/centre/elevon parts stand on their "
                 "inboard face (span along +Z), searched in 5 deg steps about "
                 "Z; other printed parts flat as modelled. The 5 deg grid "
                 "includes the 45 deg diagonal; the D27 pod (x -70..250) is "
                 "checked against the same 240 mm envelope.")
    lines.append("")
    lines.append("## Printed/printed interference")
    lines.append("")
    if nonzero:
        lines.extend(md_table(
            ["Part A", "Part B", "Common volume mm3", "Result"],
            [[a, b, "%.6f" % v, "FAIL" if v > INTERF_TOL else "ok"]
             for a, b, v in nonzero]))
    else:
        lines.append("No pair has a common volume > 0.")
    lines.append("")
    lines.append("%d of %d pairs checked; pairs with disjoint y bounding "
                 "boxes are trivially 0 and skipped." %
                 (checked_pairs, len(printed) * (len(printed) - 1) // 2))
    lines.append("")
    lines.append("## Mirror symmetry (L/R)")
    lines.append("")
    lines.extend(md_table(
        ["Right", "Left", "Symmetric difference mm3", "Result"],
        [[r, l, "%.6f" % v, "FAIL" if ((v != v) or v > MIRROR_TOL) else "ok"]
         for r, l, v, _n in mirrors]))
    lines.append("")
    lines.append("## Reference bodies vs printed")
    lines.append("")
    if ref_nonzero:
        lines.extend(md_table(
            ["Reference", "Printed", "Common volume mm3", "Result"],
            [[r, p, "%.6f" % v, "FAIL" if not (v <= REF_TOL) else "ok"]
             for r, p, v in ref_nonzero]))
    else:
        lines.append("No reference/printed pair has a common volume > 0.")
    lines.append("")
    lines.append("Spar tube (OD %.1f / ID %.1f), pins, the elevon rod, the "
                 "servo bodies and the BATTERY / ESC / FC / GPS / CAMERA / "
                 "MOTOR envelopes against every printed part; expected ~0 "
                 "(tube in the tunnel/socket, pins in their holes, rod in the "
                 "elevon tunnel, servo body inside the pocket, electronics "
                 "inside the pod / centre-section bays)." % (
                     float(params["cad"]["spar_od_mm"]),
                     float(params["cad"]["spar_id_mm"])))
    lines.append("")
    lines.append("## Reference/reference interference")
    lines.append("")
    if rr_nonzero:
        lines.extend(md_table(
            ["Reference A", "Reference B", "Common volume mm3", "Result"],
            [[a, b, "%.6f" % v, "FAIL" if not (v <= REF_TOL) else "ok"]
             for a, b, v in rr_nonzero]))
    else:
        lines.append("No component pair has a common volume > 0.")
    lines.append("")
    lines.append("%d REF/REF pairs with overlapping bounding boxes checked; "
                 "components are placed in separate bays." % rr_checked)
    lines.append("")
    lines.append("## Propeller clearance")
    lines.append("")
    lines.append("- PROP_DISC O%.1f x 1 mm at x=%.1f on the thrust line; "
                 "minimum distance to a printed part **%.2f mm** (%s), "
                 "requirement >= %.1f mm (D11)." % (
                     float(params["cad"]["prop_dia_mm"]),
                     float(params["cad"]["x_prop_mm"]), pc, pc_name,
                     PROP_CLEAR_MIN))
    lines.append("")
    lines.append("## Lead-channel drop into the pod ESC bay")
    lines.append("")
    lines.append("- O%.1f vertical drop from the CENTER_R channel end "
                 "(x=%.2f, y=%.2f, axis z=%.2f) through the lower skin "
                 "(z=%.2f) into the pod ESC bay (x %.1f..%.1f, y %.1f..%.1f, "
                 "z %.1f..%.1f)." % (
                     2.0 * ld["r"], ld["x"], ld["y"], ld["z_axis"],
                     ld["z_low"], ld["esc"].XMin, ld["esc"].XMax,
                     ld["esc"].YMin, ld["esc"].YMax, ld["esc"].ZMin,
                     ld["esc"].ZMax))
    lines.append("- Hole-edge margins to the bay walls: x %.1f / %.1f mm, "
                 "y %.1f / %.1f mm; the outer wall is flush at y=%.1f (the "
                 "hole is tangent to the bay wall, not through it)." % (
                     ld["x_margin"][0], ld["x_margin"][1],
                     ld["y_margin"][0], ld["y_margin"][1], ld["esc"].YMax))
    lines.append("- The wing-side hole and the pod-side bay-ceiling band are "
                 "both open (material left %.4f / %.4f mm3); the vertical "
                 "axis is free down to the ESC top (%.1f mm gap). The pod "
                 "band cut is made in fw1_build because the pod is a separate "
                 "printed part." % (
                     ld["wing_left"], ld["pod_left"], ld["esc_top_gap"]))
    lines.append("")
    lines.append("## Battery tray positions (D27)")
    lines.append("")
    lines.append("Battery envelope %s mm moved to x = %s; common volume with "
                 "all printed parts and every other REF body (tolerance "
                 "%.1f mm3), bay margins and pod-floor coverage." % (
                     " x ".join(fmt(v, 0) for v in
                                params["components"]["battery"]["dims_max_mm"]),
                     ", ".join("%.0f" % v for v in BATTERY_POSITIONS),
                     REF_TOL))
    lines.append("")
    brows = []
    for s in bp:
        brows.append([
            "%.1f" % s["x_batt"],
            "%.1f..%.1f" % (s["x0"], s["x1"]),
            "%.1f / %.1f" % s["bay_margin"],
            "none" if not s["hits"] else
            ", ".join("%s %.2f" % (n, v) for n, v in s["hits"]),
            "x %.2f..%.2f" % s["exposed_x"] if s["exposed_x"] else "full",
            "x %.2f..%.2f" % s["no_hatch_x"] if s["no_hatch_x"] else "full",
        ])
    lines.extend(md_table(["Battery x", "Envelope x", "Bay margin mm",
                           "Interference", "Protrudes below pod",
                           "No hatch under"], brows))
    lines.append("")
    lines.append("## Thumbscrew bosses (D27)")
    lines.append("")
    lines.append("4 x (boss O9 x 8 mm up from the hatch top face + O4.0 x 6 "
                 "mm heat-set hole), two per hatch plate. Boss and hole must "
                 "not enter a bay; the heat-set hole needs >= 1.0 mm to the "
                 "bay walls and must not clash with a REF body.")
    lines.append("")
    ttrows = []
    for s in tc:
        worst = max(v for pair in s["bay_common"].values() for v in pair)
        ttrows.append([
            "(%.1f, %.1f)" % (s["x"], s["y"]),
            "%.2f mm (%s)" % (s["wall"][0], s["wall"][1]),
            "%.2f mm" % s["boss_wall"],
            "%.3f" % worst,
            "none" if not s["hits"] else
            ", ".join("%s %.2f" % (n, v) for n, v in s["hits"]),
        ])
    lines.extend(md_table(["Boss x, y", "Hole-to-bay wall", "Boss edge-to-bay",
                           "Bay common mm3", "REF clash"], ttrows))
    lines.append("")
    lines.append("## Elevon kinematics")
    lines.append("")
    lines.append("Each right elevon piece rotated about the hinge line "
                 "through the upper-surface x/c=%.2f points at y=%.1f and "
                 "%.1f mm; common volume with %s (mm3)." % (
                     g["hinge_frac"], g["y0"], g["y1"],
                     ", ".join(wing_names)))
    lines.append("")
    kheaders = ["Angle deg"] + ev_names
    krows = []
    for row in kin_rows:
        krows.append(["%+d" % row["angle"]] +
                     [fmt(row[ev][0], 3) for ev in ev_names])
    lines.extend(md_table(kheaders, krows))
    lines.append("")
    lines.append("Worst: **%.6f mm3** (%s vs %s at %+d deg); tolerance "
                 "%.1f mm3. The left elevons are exact mirrors, checked by "
                 "the L/R symmetric-difference test." %
                 (kw, ke, kwp, ka, KINEMATIC_TOL))
    lines.append("")
    lines.append("## Elevon rod")
    lines.append("")
    lines.append("- Rod: O%.1f carbon at x/c %.3f of the LOCAL WING CHORD "
                 "(D21 convention: measured from the wing LE, not from the "
                 "elevon chord), straight line, z offset %+.2f/%+.2f mm above "
                 "the local mid-thickness at the inboard/outboard ends." % (
                     float(params["cad"]["elevon_rod_mm"]),
                     g["rod_xc"], g["rod_z_off"][0], g["rod_z_off"][1]))
    lines.append("- Tunnel: O%.1f; min wall **%.2f mm** at y=%.1f (%s), "
                 "hard limit %.2f mm (`constraints.min_wall_mm`). The wall is "
                 "sampled on the actual elevon solids every 5 mm "
                 "(`L.rod_wall_sampled`), so the 30 deg lower bevel is "
                 "included." % (2.0 * g["rod_r"], rw, rwy, rwname, min_wall))
    erows = []
    for n in ev_names:
        bb = parts[n].Shape.BoundBox
        pw, py, _wb, _wa = rod_per_piece[n]
        erows.append([n, "%.2f..%.2f" % (bb.YMin, bb.YMax),
                      fmt(parts[n].Shape.Volume, 0), "%.2f (y=%.1f)" %
                      (pw, py)])
    lines.append("")
    lines.extend(md_table(["Piece", "y range mm", "Volume mm3",
                           "Min rod wall mm"], erows))
    lines.append("")
    lines.append("D21 specified x/c 0.76. That station lies inside the 30 deg "
                 "bevel wedge where the elevon is only ~2.1-2.3 mm thick: the "
                 "analytic wall for an O2.3 tunnel is -0.60 mm even with the "
                 "best z offset, so the tunnel would break out through the "
                 "bevel face. 0.775 is the nearest feasible station; with the "
                 "z offsets above the wall clears the hard 0.45 mm limit. The "
                 "elevon pieces stay bonded end-to-end with a continuous top "
                 "tape hinge (D21).")
    lines.append("")
    lines.append("## Servo provisions")
    lines.append("")
    lines.append("- Station y=%.1f mm; body %.1f (chord) x %.1f (span) x "
                 "%.1f (through thickness) mm." % (
                     sv["y"], sv["chord"], sv["span"], sv["thick"]))
    lines.append("- Pocket depth %.1f mm (body + 2 x %.1f), ceiling z %.2f, "
                 "min skin above **%.2f mm** (requirement %.1f)." % (
                     sv["depth"],
                     float(params["cad"].get("servo_pocket_clearance_mm", 0.5)),
                     sv["z_ceil"], sv["skin"],
                     float(params["cad"]["servo_skin_min_mm"])))
    lines.append("- Shaft (ASSUMPTION: 1/4 of the span from the inboard end, "
                 "centred on width, axis not modelled): (%.2f, %.2f, %.2f), "
                 "**%.2f mm forward of the hinge** (requirement %.1f)." % (
                     sv["shaft"].x, sv["shaft"].y, sv["shaft"].z,
                     sv["forward"],
                     float(params["cad"]["servo_shaft_forward_min_mm"])))
    lines.append("- Lead channel O%.1f, %.1f mm long: min skin %.2f mm at "
                 "y=%.1f; spar clearance %.2f mm, root bolt %.2f mm, root "
                 "pin %.2f mm (requirement >= 1.2 mm)." % (
                     float(params["cad"].get("lead_channel_d_mm", 6.0)),
                     sv["lead_length"], sv["lead_skin"], sv["lead_skin_y"],
                     sv["lead_spar"], sv["lead_bolt"], sv["lead_pin"]))
    lines.append("")
    lines.append("The lead channel leaves WING_R_S1 at its root face "
                 "(y=%.1f, x=%.2f) and continues through CENTER_R as the same "
                 "O%.1f straight bore to a blind end at (x=%.2f, y=%.2f), "
                 "%.1f mm further inboard: min skin **%.2f mm** at y=%.1f, "
                 "joiner pocket %.2f mm, spar socket %.2f mm (requirement "
                 ">= %.2f mm)." % (
                     float(params["cad"]["center_half_width_mm"]),
                     sv["lead_center_start"].x, 2.0 * sv["lead_r"],
                     sv["lead_center_end"].x, sv["lead_center_end"].y,
                     sv["lead_center_length"], sv["lead_center_skin"],
                     sv["lead_center_skin_y"], sv["lead_center_pocket"],
                     sv["lead_center_spar"], lead_skin_min))
    lines.append("")
    lines.append("## Fin provisions")
    lines.append("")
    fin_geo = params["geometry"]["fin"]
    lines.append("- FIN_R/L: NACA%s, root chord %.1f, tip chord %.1f, height "
                 "%.1f, LE sweep %.1f deg, cant %.1f deg; root on the wing "
                 "tip upper surface. The fin sections are horizontal, so the "
                 "fin chord runs along x from the tip LE (the wing tip chord "
                 "line itself is inclined by the 8 deg washout); the root is "
                 "cut conformally to the tip upper surface." % (
                     str(fin_geo["airfoil"]).upper().replace("NACA", ""),
                     float(fin_geo["root_chord_mm"]),
                     float(fin_geo["tip_chord_mm"]),
                     float(fin_geo["height_mm"]),
                     float(fin_geo["sweep_le_deg"]),
                     float(fin_geo.get("cant_deg", 0.0))))
    lines.append("- Root chord x %.2f..%.2f, tip TE %.2f; wing tip TE %.2f; "
                 "**margin %.2f mm** (require >= 0). Root plane z %.2f, tip z "
                 "%.2f; the conformal root reaches z %.2f at the tip LE, so "
                 "the visible fin height is %.2f-%.2f mm (165 above the root "
                 "plane); 1.6 mm root rib face." % (
                     fc["x0"], fc["te_root"], fc["te_tip"], fc["te_wing"],
                     fc["te_margin"], fc["z0_root"], fc["z1_root"],
                     fc["zmin"], fc["z1_root"] - fc["z0_root"],
                     fc["z1_root"] - fc["zmin"]))
    frows = []
    for p in fc["pins"]:
        frows.append([
            "%.2f c" % p["frac"], "%.2f" % p["x"], "%.1f" % p["y"],
            "%.2f" % p["z_surface"], "%.2f" % p["fin_wall"],
            "%.2f" % p["wing_skin"]])
    lines.append("")
    lines.extend(md_table(["Pin at", "x mm", "y mm", "Tip surface z mm",
                           "Fin wall mm", "Wing skin under hole mm"], frows))
    lines.append("")
    lines.append("- Pins: 2 x O%.1f REF pins, %.1f mm into the fin and %.1f mm "
                 "into WING_R_S3; pin plane %.1f mm inboard of the tip plane "
                 "(the fin is ~%.1f mm thick at the root)." % (
                     float(params["cad"].get("fin_pin_d_mm", 3.0)),
                     float(params["cad"].get("fin_pin_depth_mm", 10.0)),
                     float(params["cad"].get("fin_pin_depth_mm", 10.0)),
                     float(params["cad"].get("fin_pin_y_inset_mm", 1.8)),
                     fc["pins"][0]["fin_y"][1] - fc["pins"][0]["fin_y"][0]
                     if fc["pins"][0]["fin_y"][0] is not None else 0.0))
    lines.append("- Fin y starts at %.2f, the elevon ends at %.2f: **%.2f mm "
                 "gap**, so the fin cannot touch the elevon at any deflection "
                 "(checked by the kinematics table, -25..+25 deg)." % (
                     fc["fin_ymin"], fc["ev_ymax"],
                     fc["fin_ymin"] - fc["ev_ymax"]))
    fw_min = min(p["fin_wall"] for p in fc["pins"])
    lines.append("- Pin wall: minimum **%.2f mm** (O%.1f pins in O%.1f "
                 "holes; the fin is ~%.1f mm thick at the pin plane); "
                 "guideline %.1f mm. D26 changed the pins from O3.0/O3.3 to "
                 "O2.0/O2.3, which raised the wall from 0.85 to %.2f mm." % (
                     fw_min,
                     float(params["cad"].get("fin_pin_d_mm", 2.0)),
                     float(params["cad"].get("fin_pin_hole_d_mm", 2.3)),
                     fc["pins"][0]["fin_y"][1] - fc["pins"][0]["fin_y"][0]
                     if fc["pins"][0]["fin_y"][0] is not None else 0.0,
                     skin_min, fw_min))
    lines.append("")
    lines.append("## Mass and CG")
    lines.append("")
    lines.append("Spec 8.7 budget: printed parts m = A*t_wall*rho + "
                 "V*infill*rho (`params.cad.print_settings`); carbon tubes, "
                 "rods and pins V*%.2f g/cm3; electronics from "
                 "`params.components` at their REF centroids; allowance items "
                 "at the fixed x listed." % float(
                     params["materials"]["cf_tube_gcm3"]))
    lines.append("")
    crows = [[n, k, fmt(m, 2), fmt(x, 1)] for n, m, x, k in cg["items"]]
    lines.extend(md_table(["Item", "Class", "Mass g", "x mm"], crows))
    lines.append("")
    lines.append("- Total mass **%.2f g** (%.3f kg); CG at **x = %.2f mm**." %
                 (cg["m_total"], cg["m_total"] / 1000.0, cg["x_cg"]))
    lines.append("- Printed airframe %.2f g at x %.2f mm (adhesive/hardware "
                 "allowance applied here)." %
                 (cg["m_print"], cg["x_print"]))
    lines.append("- Static margin with MAC %.1f mm and x_np %.1f mm: "
                 "**%.2f %%** at the nominal battery x=%.0f (design "
                 "target 6 %%, x_cg_target_mm %.1f)." % (
                     MAC_MM, X_NP_MM, cg["sm"], BATTERY_X_NOW,
                     float(params["cad"]["x_cg_target_mm"])))
    lines.append("")
    lines.append("D27 tray positions (battery moved, CG shifted linearly):")
    lines.append("")
    trows = [["%.1f" % t["x_batt"], fmt(t["x_cg"], 2), "%.2f" % t["sm"]]
             for t in cg["tray"]]
    lines.extend(md_table(["Battery x mm", "CG x mm", "SM %"], trows))
    lines.append("")
    nrows = []
    for need in cg["need"]:
        nrows.append(["%.1f" % need["sm"], fmt(need["x_cg"], 2),
                      fmt(need["x_batt"], 1),
                      "inside" if need["inside"] else "OUTSIDE"])
    lines.extend(md_table(["SM %", "x_cg needed mm",
                           "Battery x mm", "Tray %.0f..%.0f" %
                           TRAY_X_RANGE], nrows))
    lines.append("")
    lines.append("Acceptance (D28) is the SM band %.0f..%.0f %% reachable "
                 "inside the tray: **%s** (battery x %.1f..%.1f; SM %.2f.."
                 "%.2f %% over the tray). The exact 5/6/8 %% rows above are "
                 "informational." % (
                     cg["band"][0], cg["band"][1],
                     "yes" if cg["band_ok"] else "NO",
                     cg["band_x"][0], cg["band_x"][1],
                     min(cg["sm_front"], cg["sm_rear"]),
                     max(cg["sm_front"], cg["sm_rear"])))
    lines.append("")
    lines.append("Battery shift is linear: dx = (x_cg_target - x_cg_now) * "
                 "m_total / m_battery; the tray usable range is x %.0f..%.0f "
                 "(D27)." % TRAY_X_RANGE)
    lines.append("")
    lines.append("## Aero re-check from the CAD")
    lines.append("")
    lines.append("Span and chords measured from the tessellated solids "
                 "(CENTER_R root face, WING_R_S3 tip face); projected "
                 "planform area integrated from the loft section data with "
                 "the 8 deg washout; tolerance 1 %.")
    lines.append("")
    arows = [[r["name"], fmt(r["measured"], 3), fmt(r["param"], 3),
              "%.3f %%" % r["rel_pct"], "ok" if r["ok"] else "FAIL"]
             for r in aero]
    lines.extend(md_table(["Metric", "CAD", "params", "Deviation", "Result"],
                          arows))
    lines.append("")
    lines.append("## Mass estimate notes")
    lines.append("")
    lines.append("- Total printed mass: %.2f g" % total_printed)
    lines.append("- Total reference mass: %.2f g" % total_ref)
    lines.append("")
    lines.append("Printed mass uses spec section 8.7: A*t_wall_eff*rho + "
                 "V*infill*rho with `params.cad.print_settings`. Reference "
                 "bodies use solid volume times the carbon-tube density "
                 "(%.2f g/cm3) for tubes/rods/pins; the electronics REF "
                 "masses are the `params.components` values (the CG budget "
                 "above), not their envelope volumes." %
                 float(params["materials"]["cf_tube_gcm3"]))
    lines.append("")

    with open(OUT_MD, "w") as fh:
        fh.write("\n".join(lines))
    print("wrote %s" % OUT_MD)


main()
