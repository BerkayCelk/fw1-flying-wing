"""
Generate the AVL geometry file for the final FW-1 flying wing from params.yaml.

Output: analysis/avl/fw1.avl  (units: metres; x aft, y right, z up)

Model:
  - right wing half, mirrored with YDUPLICATE 0.0 (full aircraft, IYsym 0)
  - trapezoidal planform: linear chord, LE sweep, linear washout (Ainc 0 at root)
  - s5010 section everywhere (AFILE), per-section CD(CL) from the Re = 200 000 polar
  - elevator + aileron hinge at 0.75 c on the elevon span (0.25..0.95 of semispan),
    elevator gain +1 / SgnDup +1, aileron gain +1 / SgnDup -1
  - vertical fins at the wing tips, NACA 0008, YDUPLICATE 0.0

Run: .venv/bin/python analysis/avl_model.py
"""

import json
import math
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
PARAMS_PATH = ROOT / "params.yaml"
OUT_PATH = ROOT / "analysis" / "avl" / "fw1.avl"
MASS_PATH = ROOT / "analysis" / "avl" / "fw1.mass"
MASS_JSON = ROOT / "analysis" / "results" / "mass_properties.json"
BATT_X_SWEEP_MM = (139.0, 159.0, 179.0)
AIRFOIL_PATH = ROOT / "analysis" / "airfoils" / "s5010.dat"
POLAR_PATH = ROOT / "analysis" / "results" / "airfoil_polars" / "s5010_Re200000.csv"

NCHORD = 10
NSPAN = 40
CSPACE = 1.0
SSPACE = 1.0            # cosine spacing (AVL doc: +1.0 = cosine, clustered at both ends)
FIN_NCHORD = 8
FIN_NSPAN = 12


def load_params():
    with open(PARAMS_PATH) as f:
        return yaml.safe_load(f)


def mac_and_area(b, c_root, c_tip):
    """Planform area and MAC of a linearly tapered wing."""
    sref = 0.5 * (c_root + c_tip) * b
    lam = c_tip / c_root
    mac = (2.0 / 3.0) * c_root * (1.0 + lam + lam**2) / (1.0 + lam)
    return sref, mac


def select_cdcl_points(polar_path):
    """Three (CL, CD) points for AVL's parabolic CD(CL): lowest-CL point, the
    drag minimum, and the highest CL still inside the low-drag bucket."""
    rows = []
    with open(polar_path) as f:
        header = f.readline()
        for line in f:
            if not line.strip():
                continue
            parts = line.strip().split(",")
            rows.append((float(parts[1]), float(parts[2])))   # CL, CD
    if not rows:
        raise RuntimeError(f"empty polar file: {polar_path}")

    lo = min(rows, key=lambda r: r[0])                     # lowest converged CL
    cd_min_row = min(rows, key=lambda r: r[1])             # drag minimum
    bucket = [r for r in rows if r[1] <= 1.5 * cd_min_row[1]]
    hi = max(bucket, key=lambda r: r[0])                   # high CL, pre-stall
    pts = sorted([lo, cd_min_row, hi], key=lambda r: r[0])
    return pts, cd_min_row


def fin_sections(p):
    """Fin root/tip LE x, y, z and chords (right fin, y = +b/2)."""
    g = p["geometry"]
    fin = g["fin"]
    b = g["span_mm"] / 1000.0
    c_root = g["c_root_mm"] / 1000.0
    c_tip = g["c_tip_mm"] / 1000.0
    sweep = math.radians(g["sweep_le_deg"])
    height = fin["height_mm"] / 1000.0
    x_root = 0.5 * b * math.tan(sweep)                     # wing-tip LE at y = b/2
    x_tip = x_root + height * math.tan(math.radians(fin["sweep_le_deg"]))
    y = 0.5 * b
    return {
        "y_m": y,
        "x_root_m": x_root,
        "x_tip_m": x_tip,
        "z_tip_m": height,
        "c_root_m": fin["root_chord_mm"] / 1000.0,
        "c_tip_m": fin["tip_chord_mm"] / 1000.0,
    }


def write_avl(p, out_path):
    g = p["geometry"]
    fin = g["fin"]
    b = g["span_mm"] / 1000.0
    semi = 0.5 * b
    c_root = g["c_root_mm"] / 1000.0
    c_tip = g["c_tip_mm"] / 1000.0
    sweep = math.radians(g["sweep_le_deg"])
    washout = g["washout_deg"]
    hinge = 1.0 - g["elevon_chord_frac"]

    sref, mac = mac_and_area(b, c_root, c_tip)
    xref = p["cad"]["x_cg_target_mm"] / 1000.0

    pts, cd_min_row = select_cdcl_points(POLAR_PATH)
    cdcl = " ".join(f"{cl:.5f} {cd:.6f}" for cl, cd in pts)

    def chord_at(y):
        return c_root + (c_tip - c_root) * (y / semi)

    def ainc_at(y):
        return -washout * (y / semi)

    sections = [
        # (y_frac, comment, has_elevon_control)
        (0.0, "root (symmetry plane)", False),
        (g["elevon_y_start_frac"], "elevon inboard end", True),
        (g["elevon_y_end_frac"], "elevon outboard end", True),
        (1.0, "wing tip", False),
    ]

    lines = []
    lines.append("FW-1 final flying wing (P3: b=%.1f mm, sweep %.0f deg, washout %.0f deg)"
                 % (g["span_mm"], g["sweep_le_deg"], washout))
    lines.append("0.0")
    lines.append("0 0 0.0")
    lines.append("%.6f %.6f %.6f" % (sref, mac, b))
    lines.append("%.6f 0.000000 0.000000" % xref)
    lines.append("")
    lines.append("# ---------------------------------------------------------------")
    lines.append("# Wing, right half, mirrored about y = 0 by YDUPLICATE")
    lines.append("# ---------------------------------------------------------------")
    lines.append("SURFACE")
    lines.append("Wing")
    lines.append("%d %g %d %g" % (NCHORD, CSPACE, NSPAN, SSPACE))
    lines.append("YDUPLICATE")
    lines.append("0.0")
    for yfrac, comment, has_control in sections:
        y = yfrac * semi
        xle = y * math.tan(sweep)
        c = chord_at(y)
        ainc = ainc_at(y)
        lines.append("")
        lines.append("# y = %.4f m  (%s);  c = %.4f m, Ainc = %.3f deg"
                     % (y, comment, c, ainc))
        lines.append("SECTION")
        lines.append("%.6f %.6f 0.000000 %.6f %.4f" % (xle, y, c, ainc))
        lines.append("AFILE")
        lines.append(AIRFOIL_PATH.relative_to(ROOT).as_posix())   # AVL runs with cwd = repo root
        lines.append("CDCL")
        lines.append(cdcl)
        if has_control:
            lines.append("CONTROL")
            lines.append("elevator 1.0 %.4f 0.0 0.0 0.0 1.0" % hinge)
            lines.append("CONTROL")
            lines.append("aileron  1.0 %.4f 0.0 0.0 0.0 -1.0" % hinge)

    lines.append("")
    lines.append("# ---------------------------------------------------------------")
    lines.append("# Twin fins at the wing tips")
    lines.append("# ---------------------------------------------------------------")
    fs = fin_sections(p)
    lines.append("SURFACE")
    lines.append("Fin")
    lines.append("%d %g %d %g" % (FIN_NCHORD, CSPACE, FIN_NSPAN, SSPACE))
    lines.append("YDUPLICATE")
    lines.append("0.0")
    # AVL doc: a vertical tail is most conveniently ordered top-to-bottom so that
    # positive section cl gives positive yaw moment; the mirror gives the other fin.
    lines.append("")
    lines.append("# tip (z = %.4f m), chord %.3f m, NACA %s"
                 % (fs["z_tip_m"], fs["c_tip_m"], fin["airfoil"]))
    lines.append("SECTION")
    lines.append("%.6f %.6f %.6f %.6f 0.0000"
                 % (fs["x_tip_m"], fs["y_m"], fs["z_tip_m"], fs["c_tip_m"]))
    lines.append("NACA")
    lines.append("%s" % fin["airfoil"].replace("naca", ""))
    lines.append("")
    lines.append("# root (z = 0, at the wing-tip LE), chord %.3f m" % fs["c_root_m"])
    lines.append("SECTION")
    lines.append("%.6f %.6f 0.000000 %.6f 0.0000"
                 % (fs["x_root_m"], fs["y_m"], fs["c_root_m"]))
    lines.append("NACA")
    lines.append("%s" % fin["airfoil"].replace("naca", ""))
    lines.append("")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n")
    return {
        "sref_m2": sref,
        "mac_m": mac,
        "bref_m": b,
        "xref_m": xref,
        "cdcl_points": pts,
        "cd_min": cd_min_row,
    }


def point_tensor(mass, r):
    """Point-mass inertia tensor about the origin: m (r.r d_ij - r_i r_j)."""
    x, y, z = r
    return [
        [mass * (y * y + z * z), -mass * x * y, -mass * x * z],
        [-mass * x * y, mass * (x * x + z * z), -mass * y * z],
        [-mass * x * z, -mass * y * z, mass * (x * x + y * y)],
    ]


def mass_case(battery_x_mm=None):
    """Mass and inertia data for one battery-tray position (None = nominal).

    The JSON stores the full tensor only for the nominal battery position; the
    tray variants carry just the diagonal.  The battery shift is treated exactly
    with the parallel-axis theorem (only the battery item moves, its own inertia
    is unchanged), which reproduces the JSON CG exactly and its diagonals to
    within ~1e-5 kg m2; the variant cross products are taken from that shift.

    AVL's mass file wants the raw products of inertia Ixy = int(x*y) dm,
    Ixz = int(x*z) dm, Iyz = int(y*z) dm (amass.f reads columns 8,9,10 as
    Ixy, Ixz, Iyz and builds the tensor as [-Ixy, -Ixz, -Iyz] off-diagonal),
    NOT the tensor-convention values.  The JSON's products_of_inertia_* block
    holds exactly those raw integrals.
    """
    with open(MASS_JSON) as f:
        m = json.load(f)
    mass = m["total_mass_kg"]
    cg = list(m["cg_m"])
    tensor = m["inertia_tensor_cad_kgm2"]

    bat = next(it for it in m["items"] if it["name"] == "BATTERY")
    mb = bat["mass_g"] * 1.0e-3
    r0 = [bat["x_mm"] * 1e-3, bat["y_mm"] * 1e-3, bat["z_mm"] * 1e-3]

    if battery_x_mm is None:
        cg_used = cg
        diag = [tensor[0][0], tensor[1][1], tensor[2][2]]
        r1 = list(r0)
    else:
        tray = next(t for t in m["battery_tray"]
                    if abs(t["x_batt_mm"] - battery_x_mm) < 1e-9)
        cg_used = list(tray["cg_m"])
        diag = [tray["Ixx_kgm2"], tray["Iyy_kgm2"], tray["Izz_kgm2"]]
        r1 = [battery_x_mm * 1e-3, r0[1], r0[2]]

    # Total tensor about the geometry origin from the nominal data, shift the
    # battery, then transfer back about the new CG.
    t_org = [[tensor[i][j] + mass * point_tensor(1.0, cg)[i][j]
              for j in range(3)] for i in range(3)]
    t_org = [[t_org[i][j] - mb * point_tensor(1.0, r0)[i][j]
              + mb * point_tensor(1.0, r1)[i][j] for j in range(3)]
             for i in range(3)]
    t_cg = [[t_org[i][j] - mass * point_tensor(1.0, cg_used)[i][j]
             for j in range(3)] for i in range(3)]

    # raw products of inertia (integrals, not tensor off-diagonals)
    pxy = -t_cg[0][1]
    pxz = -t_cg[0][2]
    pyz = -t_cg[1][2]
    return {
        "battery_x_mm": battery_x_mm,
        "mass_kg": mass,
        "cg_m": cg_used,
        "Ixx": diag[0], "Iyy": diag[1], "Izz": diag[2],
        "Ixy": pxy, "Ixz": pxz, "Iyz": pyz,
        "tensor_cross_from_shift_kgm2": [t_cg[0][1], t_cg[0][2], t_cg[1][2]],
    }


def write_mass(p, out_path, battery_x_mm=None):
    """Write the AVL .mass file (SI: Lunit 1 m, Munit 1 kg, Tunit 1 s)."""
    c = mass_case(battery_x_mm)
    tag = "nominal (battery x = 159 mm)" if battery_x_mm is None else \
        "battery x = %.0f mm" % battery_x_mm
    lines = []
    lines.append("# FW-1 mass & inertia for eigenmode analysis -- %s" % tag)
    lines.append("# generated by analysis/avl_model.py from "
                 "analysis/results/mass_properties.json")
    lines.append("# axes: x aft, y right, z up, origin = root LE at the symmetry plane")
    lines.append("# (identical to the CAD axes); inertias about the aircraft CG, kg m2")
    lines.append("#")
    lines.append("# AVL data-line column order (amass.f):")
    lines.append("#   mass x y z Ixx Iyy Izz Ixy Ixz Iyz")
    lines.append("# Ixy/Ixz/Iyz are raw products of inertia: int(x*y)dm, int(x*z)dm,")
    lines.append("# int(y*z)dm -- NOT the tensor off-diagonals (-Ixy etc.).")
    lines.append("")
    lines.append("Lunit = 1.0 m")
    lines.append("Munit = 1.0 kg")
    lines.append("Tunit = 1.0 s")
    lines.append("")
    lines.append("g   = 9.81")
    lines.append("rho = 1.225")
    lines.append("")
    lines.append("# mass x y z Ixx Iyy Izz Ixy Ixz Iyz")
    data = ("%.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7e %.7e %.7e"
            % (c["mass_kg"], c["cg_m"][0], c["cg_m"][1], c["cg_m"][2],
               c["Ixx"], c["Iyy"], c["Izz"],
               c["Ixy"], c["Ixz"], c["Iyz"]))
    # GETFLT (userio.f) parses at most the first 128 characters of a line.
    if len(data) > 128:
        raise RuntimeError("mass data line too long for AVL GETFLT: %d chars"
                           % len(data))
    lines.append(data)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n")
    return c


def main():
    p = load_params()
    info = write_avl(p, OUT_PATH)
    print(f"wrote {OUT_PATH}")
    print(f"  Sref = {info['sref_m2']:.6f} m2, Cref(MAC) = {info['mac_m']:.6f} m, "
          f"Bref = {info['bref_m']:.6f} m, Xref = {info['xref_m']:.6f} m")
    print("  CDCL points (CL, CD): " + ", ".join(
        f"({cl:.4f}, {cd:.5f})" for cl, cd in info["cdcl_points"]))

    cases = [(None, MASS_PATH)]
    for bx in BATT_X_SWEEP_MM:
        if bx == 159.0:
            continue
        cases.append((bx, MASS_PATH.with_name("fw1_xbatt%.0f.mass" % bx)))
    for bx, path in cases:
        c = write_mass(p, path, bx)
        print("wrote %s  (battery %s): m = %.6f kg, CG x = %.6f m, "
              "Ixx = %.6f, Iyy = %.6f, Izz = %.6f kg m2"
              % (path, "nominal" if bx is None else "%.0f mm" % bx,
                 c["mass_kg"], c["cg_m"][0], c["Ixx"], c["Iyy"], c["Izz"]))
        print("  raw products Ixy = %.6e, Ixz = %.6e, Iyz = %.6e kg m2"
              % (c["Ixy"], c["Ixz"], c["Iyz"]))


if __name__ == "__main__":
    main()
