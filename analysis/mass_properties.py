"""FW-1 mass properties from the final CAD (Phase G, virtual flight).

Loads cad/FW1.FCStd, reuses the mass model of cad/fw1_validate.py (spec 8.7:
m = A*t_wall_eff*rho + V*infill*rho, carbon tubes solid at 1.55 g/cm3,
electronics from params.components) and builds the full inertia tensor about
the total CG.

Part inertia:
  printed parts  : shell (sum over faces, areal density t_wall_eff*rho)
                   + infill (solid MatrixOfInertia * infill*rho)
  petg_solid     : the same formula (t_wall_eff = 0, infill = 1)
  carbon tubes   : solid MatrixOfInertia * rho_cf
  electronics    : uniform boxes (REF bbox dims, datasheet mass) at REF cg
  allowances     : point masses at the fixed x of the CG budget (y=0, z=cg_z)
FreeCAD 1.1.4 MatrixOfInertia is about the body's own centre of mass and uses
the standard tensor convention (off-diagonal A12 = -integral x*y dm).

Run: tools/freecadcmd analysis/mass_properties.py
"""
import json
import math
import os
import sys

CAD_DIR = os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "cad")
ROOT = os.path.dirname(CAD_DIR)
sys.path.insert(0, CAD_DIR)

import FreeCAD
import fw1_lib as L

DOC_PATH = os.path.join(CAD_DIR, "FW1.FCStd")
OUT_JSON = os.path.join(ROOT, "analysis", "results", "mass_properties.json")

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

KG_MM3_PER_G_CM3 = 1.0e-6   # 1 g/cm3 = 1e-6 kg/mm3
KG_MM2_TO_KG_M2 = 1.0e-6    # 1 kg*mm2 = 1e-6 kg*m2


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


def cx(shape):
    """x of the volume centroid (same weighting as fw1_validate.mass_cg)."""
    solids = shape.Solids
    if len(solids) == 1:
        return float(solids[0].CenterOfMass.x)
    vol = sum(s.Volume for s in solids)
    return sum(s.CenterOfMass.x * s.Volume for s in solids) / vol


def centroid(shape):
    solids = shape.Solids
    if len(solids) == 1:
        return solids[0].CenterOfMass
    vol = sum(s.Volume for s in solids)
    v = FreeCAD.Vector(0, 0, 0)
    for s in solids:
        v = v + s.CenterOfMass * s.Volume
    return v / vol


def matrix3(m):
    """FreeCAD Base.Matrix -> 3x3 list (drop the homogeneous row/column)."""
    return [[float(m.A11), float(m.A12), float(m.A13)],
            [float(m.A21), float(m.A22), float(m.A23)],
            [float(m.A31), float(m.A32), float(m.A33)]]


def new_tensor():
    return [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]


def add_tensor(acc, matrix, mass, center, cg):
    """Parallel axis theorem: add a body tensor (about `center`) about `cg`.

    matrix units kg*mm2, mass kg, centers mm, acc kg*mm2.
    """
    dx = center.x - cg.x
    dy = center.y - cg.y
    dz = center.z - cg.z
    acc[0][0] += matrix[0][0] + mass * (dy * dy + dz * dz)
    acc[1][1] += matrix[1][1] + mass * (dx * dx + dz * dz)
    acc[2][2] += matrix[2][2] + mass * (dx * dx + dy * dy)
    acc[0][1] += matrix[0][1] - mass * dx * dy
    acc[0][2] += matrix[0][2] - mass * dx * dz
    acc[1][2] += matrix[1][2] - mass * dy * dz
    acc[1][0] = acc[0][1]
    acc[2][0] = acc[0][2]
    acc[2][1] = acc[1][2]


def solid_contrib(acc, shape, density_kg_mm3, cg):
    """Add a solid body's tensor (sum over solids) about `cg`, kg*mm2."""
    for s in shape.Solids:
        m = s.Volume * density_kg_mm3
        mm = matrix3(s.MatrixOfInertia)
        mm = [[v * density_kg_mm3 for v in row] for row in mm]
        add_tensor(acc, mm, m, s.CenterOfMass, cg)


def shell_contrib(acc, shape, areal_kg_mm2, cg):
    """Add a thin-wall shell's tensor (face mass props) about `cg`, kg*mm2."""
    for f in shape.Faces:
        mm = matrix3(f.MatrixOfInertia)
        mm = [[v * areal_kg_mm2 for v in row] for row in mm]
        m = f.Area * areal_kg_mm2
        add_tensor(acc, mm, m, f.CenterOfMass, cg)


def box_inertia(dims_mm, mass_kg):
    dx, dy, dz = dims_mm
    return [[mass_kg / 12.0 * (dy * dy + dz * dz), 0.0, 0.0],
            [0.0, mass_kg / 12.0 * (dx * dx + dz * dz), 0.0],
            [0.0, 0.0, mass_kg / 12.0 * (dx * dx + dy * dy)]]


def build_items(parts, params, printed, refs):
    """Mass/CG budget exactly as fw1_validate.mass_cg (spec 8.7)."""
    rho_cf = float(params["materials"]["cf_tube_gcm3"])
    ps_all = params["cad"]["print_settings"]
    items = []

    for n in printed:
        shape = parts[n].Shape
        mat_spec = L.material_key_for(n, params)[1]
        ps = ps_all[mat_spec]
        mass_g = L.print_mass_g(shape, mat_spec, params)
        items.append({"name": n, "cls": "printed", "mass_g": mass_g,
                      "center": centroid(shape), "shape": shape,
                      "ps": ps, "mat": mat_spec})
    carbon = [n for n in refs if n.startswith(CARBON_PREFIXES)]
    electronics = [n for n in refs if n in ELECTRONICS]
    other = [n for n in refs if n not in carbon and n not in electronics
             and n not in HARDWARE_REFS]
    if other:
        raise KeyError("unclassified REF body: %s" % ", ".join(other))
    for n in carbon:
        shape = parts[n].Shape
        items.append({"name": n, "cls": "carbon",
                      "mass_g": L.solid_mass_g(shape, rho_cf),
                      "center": centroid(shape), "shape": shape,
                      "rho_cf": rho_cf})
    for n in electronics:
        shape = parts[n].Shape
        key = ELECTRONICS[n]
        mass_g = float(params["components"][key]["mass_g"])
        bb = shape.BoundBox
        items.append({"name": n, "cls": "component", "mass_g": mass_g,
                      "center": centroid(shape), "shape": shape,
                      "dims": (bb.XLength, bb.YLength, bb.ZLength),
                      "box": True})

    m_print = sum(it["mass_g"] for it in items if it["cls"] == "printed")
    x_print = sum(it["mass_g"] * it["center"].x for it in items
                  if it["cls"] == "printed") / m_print
    servo_x = [it["center"].x for it in items
               if it["name"] in ("SERVO_R", "SERVO_L")]
    allowances = [
        ("wiring/connectors", float(params["components"]["allowances"]
                                    ["wiring_connectors_g"]), 100.0),
        ("linkage/horns (at servos)", float(params["components"]["allowances"]
                                            ["linkage_horns_g"]),
         sum(servo_x) / len(servo_x)),
        ("VTX + antenna", float(params["components"]["allowances"]
                                ["vtx_and_antenna_g"]), -50.0),
        ("prop + adapter", float(params["components"]["allowances"]
                                 ["prop_and_adapter_g"]), 305.0),
        ("adhesive/hardware (airframe c.g.)", 20.0, x_print),
    ]
    for n, m, x in allowances:
        items.append({"name": n, "cls": "allowance", "mass_g": m,
                      "center": FreeCAD.Vector(x, 0.0, 0.0), "shape": None})
    return items, x_print, m_print


def total_cg(items):
    """Mass-weighted CG from the item masses and centres (mm)."""
    mt = sum(it["mass_g"] for it in items)
    xs = ys = zs = 0.0
    for it in items:
        c = it["center"]
        m = it["mass_g"]
        xs += m * c.x
        ys += m * c.y
        zs += m * c.z
    return mt, FreeCAD.Vector(xs / mt, ys / mt, zs / mt)


def total_tensor(items, cg):
    """Tensor about `cg` (kg*mm2) from shell + infill + solid + box + point."""
    acc = new_tensor()
    for it in items:
        m = it["mass_g"] * 1.0e-3
        c = it["center"]
        cls = it["cls"]
        if cls == "printed":
            ps = it["ps"]
            rho = float(ps["rho_gcm3"])
            t = float(ps["t_wall_eff_mm"])
            infill = float(ps["infill"])
            shell_contrib(acc, it["shape"], t * rho * KG_MM3_PER_G_CM3, cg)
            solid_contrib(acc, it["shape"], infill * rho * KG_MM3_PER_G_CM3,
                          cg)
        elif cls == "carbon":
            rho = float(it.get("rho_cf", 1.55))
            solid_contrib(acc, it["shape"], rho * KG_MM3_PER_G_CM3, cg)
        elif cls == "component":
            mm = box_inertia(it["dims"], m)
            add_tensor(acc, mm, m, c, cg)
        else:  # allowance: point mass on the symmetry plane at cg height
            d = c - cg
            acc[0][0] += m * (d.y * d.y + d.z * d.z)
            acc[1][1] += m * (d.x * d.x + d.z * d.z)
            acc[2][2] += m * (d.x * d.x + d.y * d.y)
            acc[0][1] -= m * d.x * d.y
            acc[0][2] -= m * d.x * d.z
            acc[1][2] -= m * d.y * d.z
            acc[1][0] = acc[0][1]
            acc[2][0] = acc[0][2]
            acc[2][1] = acc[1][2]
    return acc


def gyration_report(tensor_kgm2, mass_kg, b_mm, len_mm):
    out = {}
    for key, idx, ref_mm, ref_name in (
            ("kx", 0, 0.5 * b_mm, "b/2"),
            ("ky", 1, len_mm, "length"),
            ("kz", 2, 0.5 * b_mm, "b/2")):
        i = tensor_kgm2[idx][idx]
        k_mm = math.sqrt(i / mass_kg) * 1000.0
        out[key + "_mm"] = k_mm
        out[key + "_pct_ref"] = 100.0 * k_mm / ref_mm
        out[key + "_ref"] = ref_name
    return out


def main():
    params = L.load_params()
    _doc, parts, printed, refs = load_document()
    items, x_print, m_print = build_items(parts, params, printed, refs)

    # point-mass allowances sit on the symmetry plane at the CG height of the
    # real items, so only their x offset enters the tensor (y = z = 0 offset)
    real = [it for it in items if it["cls"] != "allowance"]
    m_real = sum(it["mass_g"] for it in real)
    z_allow = sum(it["mass_g"] * it["center"].z for it in real) / m_real
    for it in items:
        if it["cls"] == "allowance":
            it["center"] = FreeCAD.Vector(it["center"].x, 0.0, z_allow)

    m_total_g, cg = total_cg(items)
    tensor = total_tensor(items, cg)

    m_kg = m_total_g * 1.0e-3
    kgm2 = [[v * KG_MM2_TO_KG_M2 for v in row] for row in tensor]
    pxy = -kgm2[0][1]
    pxz = -kgm2[0][2]
    pyz = -kgm2[1][2]

    # span / length for the radius-of-gyration sanity check
    span_mm = float(params["geometry"]["span_mm"])
    xmin = min(parts[n].Shape.BoundBox.XMin for n in printed + refs)
    xmax = max(parts[n].Shape.BoundBox.XMax for n in printed + refs)
    length_mm = xmax - xmin
    gy = gyration_report(kgm2, m_kg, span_mm, length_mm)

    # battery at the tray ends: shift the BATTERY centre, recompute cg + Iyy
    bat = next(it for it in items if it["name"] == "BATTERY")
    x_bat_now = bat["center"].x
    tray = []
    for bx in (139.0, 159.0, 179.0):
        shift = bx - x_bat_now
        moved = []
        for it in items:
            it2 = dict(it)
            if it["name"] == "BATTERY":
                c = it["center"]
                it2["center"] = FreeCAD.Vector(c.x + shift, c.y, c.z)
            moved.append(it2)
        m_b, cg_b = total_cg(moved)
        tb = total_tensor(moved, cg_b)
        tray.append({"x_batt_mm": bx,
                     "cg_m": [cg_b.x * 1e-3, cg_b.y * 1e-3, cg_b.z * 1e-3],
                     "mass_kg": m_b * 1.0e-3,
                     "Iyy_kgm2": tb[1][1] * KG_MM2_TO_KG_M2,
                     "Ixx_kgm2": tb[0][0] * KG_MM2_TO_KG_M2,
                     "Izz_kgm2": tb[2][2] * KG_MM2_TO_KG_M2})

    out = {
        "source": os.path.relpath(DOC_PATH, ROOT),
        "axes_cad": "x aft, y right, z up, origin = root leading edge "
                    "at the symmetry plane (mm input, m output)",
        "units": {"mass": "kg", "cg": "m", "inertia": "kg*m^2"},
        "total_mass_kg": m_kg,
        "total_mass_g": m_total_g,
        "cg_m": [cg.x * 1e-3, cg.y * 1e-3, cg.z * 1e-3],
        "inertia_tensor_cad_kgm2": kgm2,
        "products_of_inertia_cad_kgm2": {"Pxy": pxy, "Pxz": pxz,
                                         "Pyz": pyz},
        "jsbsim": {
            "frame": "structural frame x aft, y right, z up (identical to "
                     "the CAD axes); JSBSim mass_balance requires this frame",
            "negated_crossproduct_inertia": False,
            "ixx_kgm2": kgm2[0][0], "iyy_kgm2": kgm2[1][1],
            "izz_kgm2": kgm2[2][2],
            "ixy_kgm2": pxy, "ixz_kgm2": pxz, "iyz_kgm2": pyz,
            "note": "With negated_crossproduct_inertia=\"false\" JSBSim "
                    "takes ixy = integral(x*y dm) in the structural frame, "
                    "i.e. the raw products listed here. With the default "
                    "true, enter the negated values (-Pxy, -Pxz, -Pyz)."
        },
        "body_frame_xfwd_zdown": {
            "note": "same tensor rotated to x forward, y right, z down "
                    "(x -> -x, z -> -z); diagonal unchanged",
            "Pxy": -pxy, "Pxz": pxz, "Pyz": -pyz
        },
        "battery_tray": tray,
        "radius_of_gyration": gy,
        "reference_mm": {"span": span_mm, "x_extent": length_mm,
                         "x_min": xmin, "x_max": xmax},
        "budget": {"printed_mass_g": m_print,
                   "printed_cg_x_mm": x_print},
        "items": [{"name": it["name"], "class": it["cls"],
                   "mass_g": it["mass_g"], "x_mm": it["center"].x,
                   "y_mm": it["center"].y, "z_mm": it["center"].z}
                  for it in items],
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)

    print("%-34s %-10s %10s %10s" % ("item", "class", "mass g", "x mm"))
    for it in items:
        print("%-34s %-10s %10.2f %10.1f"
              % (it["name"], it["cls"], it["mass_g"], it["center"].x))
    print("-" * 66)
    print("%-34s %-10s %10.2f %10.2f"
          % ("TOTAL", "", m_total_g, cg.x))
    print("CG (m, CAD x aft/y right/z up): %.5f %.5f %.5f"
          % (cg.x * 1e-3, cg.y * 1e-3, cg.z * 1e-3))
    print("Ixx %.6e  Iyy %.6e  Izz %.6e kg m2"
          % (kgm2[0][0], kgm2[1][1], kgm2[2][2]))
    print("Pxy %.6e  Pxz %.6e  Pyz %.6e kg m2" % (pxy, pxz, pyz))
    for row in tray:
        print("battery x=%.0f mm: CG x %.2f mm, Iyy %.6e kg m2"
              % (row["x_batt_mm"], row["cg_m"][0] * 1e3,
                 row["Iyy_kgm2"]))
    print("kx %.1f mm (%.1f %% of b/2), ky %.1f mm (%.1f %% of length), "
          "kz %.1f mm (%.1f %% of b/2)"
          % (gy["kx_mm"], gy["kx_pct_ref"], gy["ky_mm"], gy["ky_pct_ref"],
             gy["kz_mm"], gy["kz_pct_ref"]))
    print("wrote %s" % OUT_JSON)


main()
