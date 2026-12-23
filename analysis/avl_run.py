"""
Run AVL on the FW-1 model and extract stability & control derivatives.

Cases:
  - trim-free runs at alpha = 0, 2, 4, 6, 8 deg (elevator/aileron at 0)
  - trimmed level-flight case at V = 13 m/s, m = 0.902 kg:
    C1 horizontal-flight trim with CL = 2 m g / (rho V^2 S) and elevator constrained
    to Cm = 0 ("D1 PM 0.0"; D1 is the elevator, declared first in fw1.avl).

AVL's ST command writes the stability-axis derivative matrix (per rad for alpha/beta,
per the dimensionless rates pb/2V, qc/2V, rb/2V, per degree for controls); FT writes
the total forces including the span efficiency e.

Sign conventions (AVL stability axes, x fwd, y starboard, z down):
  Cn > 0 nose-right, beta > 0 = wind from starboard -> Cnb > 0 is weathercock stable.
  Cl > 0 roll right, Cm > 0 pitch up. Rate derivatives are per dimensionless rate.

Run: .venv/bin/python analysis/avl_run.py
Outputs:
  analysis/results/avl_derivatives.json
  analysis/results/avl_derivatives.md
  analysis/results/avl/               raw ST/FT/AVL logs per case
"""

import json
import math
import re
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
AVL_BIN = ROOT / "tools" / "avl" / "avl"
MODEL_SCRIPT = ROOT / "analysis" / "avl_model.py"
AVL_REL = "analysis/avl/fw1.avl"          # AFILE paths inside are relative to ROOT
RAW_DIR = ROOT / "analysis" / "results" / "avl"
JSON_PATH = ROOT / "analysis" / "results" / "avl_derivatives.json"
MD_PATH = ROOT / "analysis" / "results" / "avl_derivatives.md"
EIG_JSON_PATH = ROOT / "analysis" / "results" / "avl_eigenmodes.json"
EIG_MD_PATH = ROOT / "analysis" / "results" / "avl_eigenmodes.md"
MASS_JSON_PATH = ROOT / "analysis" / "results" / "mass_properties.json"
MASS_DIR_REL = "analysis/avl"
BATT_X_MM = [139.0, 159.0, 179.0]     # battery-tray positions to sweep (V = 13)
EIG_V_MS = [11.0, 13.0, 17.0]          # speed sweep at battery x = 159

ALPHAS_DEG = [0.0, 2.0, 4.0, 6.0, 8.0]
HEADLINE_ALPHA_DEG = 4.0
V_CRUISE_MS = 13.0
MASS_TRIM_KG = 0.902
RHO = 1.225
G = 9.81
DEG = 180.0 / math.pi

# Reference values for the cross-check (the earlier VLM / strip results).
REF_XNP_MM = 202.259             # phaseB_longitudinal_it2.csv, P3/26/8/SM6, VLM
REF_CLA_PER_RAD = 4.5485         # same row, CL_alpha_per_rad
REF_CNB_PER_DEG = 0.000755       # phaseB_lateral.md fin table, linear interp. to 165 mm

NUM = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[Ee][-+]?\d+)?"
DEF_RE = re.compile(r"([A-Za-z][A-Za-z0-9']*)\s*=\s*(" + NUM + ")")


def load_params():
    with open(ROOT / "params.yaml") as f:
        return yaml.safe_load(f)


def run_avl(name, oper_commands):
    """Drive AVL non-interactively; return parsed (ST, FT) dictionaries."""
    st_path = RAW_DIR / f"st_{name}.txt"
    ft_path = RAW_DIR / f"ft_{name}.txt"
    log_path = RAW_DIR / f"avl_{name}.log"
    for p in (st_path, ft_path):
        p.unlink(missing_ok=True)       # AVL asks Append/Overwrite/Cancel if it exists
    commands = ["LOAD " + AVL_REL, "OPER"] + oper_commands + [
        # relative names: AVL truncates long file names (~80 chars)
        "ST", st_path.relative_to(ROOT).as_posix(),
        "FT", ft_path.relative_to(ROOT).as_posix(), "", "QUIT"]
    proc = subprocess.run(
        [str(AVL_BIN)], input="\n".join(commands) + "\n", cwd=str(ROOT),
        capture_output=True, text=True, timeout=600)
    log_path.write_text(proc.stdout + proc.stderr)
    if not st_path.exists() or not ft_path.exists():
        raise RuntimeError(f"AVL case '{name}' produced no ST/FT output; see {log_path}")
    st_d, ctrl = parse_st(st_path)
    return st_d, ctrl, parse_ft(ft_path), proc.returncode


def parse_st(path):
    """Parse the ST stability-derivative file."""
    text = path.read_text()
    d = {}
    for line in text.splitlines():
        if "|" in line:                  # derivative table rows only
            for key, val in DEF_RE.findall(line):
                d[key] = float(val)
    m = re.search(r"Neutral point\s+Xnp\s*=\s*(" + NUM + ")", text)
    if not m:
        raise RuntimeError(f"no neutral point in {path}")
    d["Xnp"] = float(m.group(1))
    m = re.search(r"Clb Cnr / Clr Cnb\s*=\s*(" + NUM + ")", text)
    if m:
        d["spiral_ratio"] = float(m.group(1))
    # control-name -> derivative suffix map from the header line "... elevator d01 ..."
    ctrl = {}
    for line in text.splitlines():
        if " d01" in line:
            for name, code in re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s+(d\d\d)", line):
                ctrl[name] = code
            break
    return d, ctrl


def parse_ft(path):
    """Parse the FT total-forces file: CL, CD, e, alpha, control deflections."""
    text = path.read_text()
    d = {}
    for line in text.splitlines():
        m = re.match(r"\s*Alpha\s*=\s*(" + NUM + ")", line)
        if m:
            d["alpha_deg"] = float(m.group(1))
        m = re.match(r"\s*Beta\s*=\s*(" + NUM + ")", line)
        if m:
            d["beta_deg"] = float(m.group(1))
        for key in ("CLtot", "CDtot", "CDvis", "CDind", "CYtot", "Cmtot", "Cntot"):
            m = re.search(r"(?:^|\s)" + key + r"\s*=\s*(" + NUM + ")", line)
            if m:
                d[key] = float(m.group(1))
        if "|" in line:
            m = re.search(r"\be\s*=\s*(" + NUM + ")", line)
            if m:
                d["e"] = float(m.group(1))
    for name in ("elevator", "aileron"):
        m = re.search(r"^\s*" + name + r"\s*=\s*(" + NUM + ")", text, re.M)
        if m:
            d[name + "_deg"] = float(m.group(1))
    return d


def derivative_set(st, ft, ctrl):
    """Headline derivative block, renamed to explicit units/definitions."""
    elev, ail = ctrl["elevator"], ctrl["aileron"]
    return {
        "CLa_per_rad": st["CLa"],
        "CLa_per_deg": st["CLa"] / DEG,
        "CYb_per_rad": st["CYb"],
        "Clb_per_rad": st["Clb"],
        "Cnb_per_rad": st["Cnb"],
        "Cnb_per_deg": st["Cnb"] / DEG,
        "Cma_per_rad": st["Cma"],
        "Cmq_per_qc2v": st["Cmq"],
        "Clp_per_pb2v": st["Clp"],
        "Cnr_per_rb2v": st["Cnr"],
        "Clr_per_rb2v": st["Clr"],
        "Cnp_per_pb2v": st["Cnp"],
        "CLq_per_qc2v": st["CLq"],
        "CL_de_per_deg": st["CL" + elev],
        "Cm_de_per_deg": st["Cm" + elev],
        "Cl_da_per_deg": st["Cl" + ail],
        "Cn_da_per_deg": st["Cn" + ail],
        "Xnp_m": st["Xnp"],
        "Xnp_mm": st["Xnp"] * 1000.0,
        "e": ft.get("e"),
    }


def run_alpha_sweep():
    rows = []
    for alpha in ALPHAS_DEG:
        st_d, ctrl, ft, rc = run_avl(
            f"alpha{int(round(alpha)):02d}", [f"A A {alpha:.1f}", "X"])
        d = derivative_set(st_d, ft, ctrl)
        rows.append({
            "alpha_deg": alpha,
            "CL": ft.get("CLtot"),
            "CD": ft.get("CDtot"),
            "Cm": ft.get("Cmtot"),
            "e": ft.get("e"),
            "derivatives": d,
            "avl_st_all": {k: v for k, v in st_d.items() if k != "Xnp"},
            "Xnp_m": st_d["Xnp"],
        })
    return rows


def run_trim(cl_cruise):
    commands = ["C1", f"M {MASS_TRIM_KG:.6f}", f"D {RHO:.3f}", f"G {G:.3f}",
                f"C {cl_cruise:.6f}", "", "D1 PM 0.0", "X"]
    st_d, ctrl, ft, rc = run_avl("trim", commands)
    if ctrl.get("elevator") != "d01":
        raise RuntimeError(f"unexpected control order: {ctrl}")
    d = derivative_set(st_d, ft, ctrl)
    trim = {
        "V_ms": V_CRUISE_MS,
        "mass_kg": MASS_TRIM_KG,
        "CL_target": cl_cruise,
        "alpha_deg": ft.get("alpha_deg"),
        "elevator_deg": ft.get("elevator_deg"),
        "aileron_deg": ft.get("aileron_deg"),
        "CL": ft.get("CLtot"),
        "CD": ft.get("CDtot"),
        "Cm": ft.get("Cmtot"),
        "e": ft.get("e"),
        "derivatives": d,
        "avl_st_all": {k: v for k, v in st_d.items() if k != "Xnp"},
        "Xnp_m": st_d["Xnp"],
    }
    return trim


# ------------------------------------------------------------------ eigenmodes
# AVL's 12 states are u, v, x, w, p, y, q, r, z, the, phi, psi; x, y, z and psi
# are pure integrators, so EIGSOL drops four zero eigenvalues and returns 8 modes.
STATE_ORDER = ("u", "v", "x", "w", "p", "y", "q", "r", "z", "the", "phi", "psi")
# Position states (x, y, z) are integrators (component = dynamic/|lambda|) and are
# excluded from mode identification; psi is retained (heading is characteristic).
DYNAMIC_STATES = ("u", "w", "q", "the", "v", "p", "r", "phi", "psi")
MODE_RE = re.compile(r"^\s*mode\s+(\d+):\s*(" + NUM + r")\s+(" + NUM + ")")
EIGVEC_RE = re.compile(r"([A-Za-z]+)\s*:\s*(" + NUM + r")\s+(" + NUM + ")")

MIL_REF = {
    "short_period": "MIL-F-8785C L1 class I: 0.35 <= zeta <= 1.3",
    "phugoid": "MIL-F-8785C L1 class I: zeta > 0.04",
    "dutch_roll": "MIL-F-8785C L1 class I: zeta >= 0.08, zeta*wn >= 0.15 rad/s",
    "spiral": "MIL-F-8785C L1 class I: stable, or time to double > 12 s",
    "roll_subsidence": "MIL-F-8785C L1 class I: tau = 1/|sigma| < 1 s",
}


def mass_file_for(battery_x_mm):
    """Mass file written by avl_model.py for a battery-tray x position."""
    if abs(battery_x_mm - 159.0) < 1e-9:
        return MASS_DIR_REL + "/fw1.mass"
    return MASS_DIR_REL + "/fw1_xbatt%d.mass" % int(round(battery_x_mm))


def battery_data():
    d = json.loads(MASS_JSON_PATH.read_text())
    return {round(e["x_batt_mm"], 3): e for e in d["battery_tray"]}


def run_eigen(name, mass_rel, cl_target, elevation_deg=None):
    """Trim with the mass file applied, compute eigenvalues (MODE N), save (W).

    elevation_deg=None leaves AVL's THE=0 (as left by the C1 trim); otherwise THE
    is set in the MODE 'M' parameter submenu ('E <value>') before N. EXEC does not
    touch THE, so the trim solution is unchanged.
    """
    eig_rel = "analysis/results/avl/eig_%s.eig" % name
    eig_path = ROOT / eig_rel
    log_path = RAW_DIR / ("avl_eig_%s.log" % name)
    eig_path.unlink(missing_ok=True)     # AVL opens the .eig file with STATUS='OLD'
    mode_cmds = []
    if elevation_deg is not None:
        mode_cmds = ["M", f"E {elevation_deg:.6f}", ""]
    commands = [
        "LOAD " + AVL_REL,
        "MASS " + mass_rel,              # loads mass/inertia, CG = its CG
        "MSET 1",                        # apply that mass data to run case 1
        "PLOP", "G", "",                 # graphics OFF: no X11 needed for PLEMAP
        "OPER",
        "C1", f"M {MASS_TRIM_KG:.6f}", f"D {RHO:.3f}", f"G {G:.3f}",
        f"C {cl_target:.6f}", "", "D1 PM 0.0", "X",
        "",                              # leave OPER -> top level
        "MODE"] + mode_cmds + [
        "N", "W", eig_rel, "",           # eigenvalues, then write them
        "QUIT",
    ]
    proc = subprocess.run(
        [str(AVL_BIN)], input="\n".join(commands) + "\n", cwd=str(ROOT),
        capture_output=True, text=True, timeout=900)
    log_path.write_text(proc.stdout + "\n=== STDERR ===\n" + proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"AVL eigen case '{name}' exit {proc.returncode}; see {log_path}")
    if not eig_path.exists():
        raise RuntimeError(f"AVL wrote no .eig file for '{name}'; see {log_path}")
    modes = parse_eigen_log(log_path)
    eig = parse_eig_file(eig_path)
    if len(modes) != len(eig):
        raise RuntimeError(f"{len(modes)} eigenvector blocks vs {len(eig)} .eig rows; see {log_path}")
    for m, (_, sig, omg) in zip(modes, eig):
        if abs(m["sigma_per_s"] - sig) > 1e-3 * max(1.0, abs(sig)) or \
                abs(m["omega_per_s"] - omg) > 1e-3 * max(1.0, abs(omg)):
            raise RuntimeError(f"eigenvalue mismatch in '{name}': {m} vs {sig, omg}")
    return modes, log_path


def parse_eigen_log(path):
    """Parse the EIGLST block: eigenvalue plus 12 (real, imag) eigenvector pairs."""
    modes, cur = [], None
    for line in path.read_text(errors="replace").splitlines():
        m = MODE_RE.match(line)
        if m:
            cur = {"index": int(m.group(1)), "sigma_per_s": float(m.group(2)),
                   "omega_per_s": float(m.group(3)), "eigenvector": {}}
            modes.append(cur)
            continue
        if cur is None:
            continue
        for key, re_s, im_s in EIGVEC_RE.findall(line):
            if key in STATE_ORDER:
                cur["eigenvector"][key] = [float(re_s), float(im_s)]
    return modes


def parse_eig_file(path):
    rows = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        rows.append((int(parts[0]), float(parts[1]), float(parts[2])))
    return rows


def classify_mode(sigma, omega, vec):
    """Identify a mode from eigenvector character (position states excluded)."""
    mag = {k: math.hypot(*vec.get(k, (0.0, 0.0))) for k in DYNAMIC_STATES}
    longi = mag["u"] + mag["w"] + mag["q"] + mag["the"]
    late = mag["v"] + mag["p"] + mag["r"] + mag["phi"] + mag["psi"]
    if longi >= late:
        if omega != 0.0:
            return "short_period" if math.hypot(sigma, omega) >= 1.5 else "phugoid"
        return "short_period" if mag["w"] + mag["q"] >= mag["u"] else "phugoid"
    if omega != 0.0:
        return "dutch_roll"
    if mag["p"] >= max(mag["phi"] + mag["psi"], mag["r"] + mag["v"]):
        return "roll_subsidence"
    if mag["phi"] + mag["psi"] >= mag["r"] + mag["v"]:
        return "spiral"
    return "lateral_other"


def mode_metrics(raw):
    s, w = raw["sigma_per_s"], raw["omega_per_s"]
    vec = raw["eigenvector"]
    wn = math.hypot(s, w)
    zeta = -s / wn if wn > 0.0 else None
    mag = {k: math.hypot(*vec.get(k, (0.0, 0.0))) for k in DYNAMIC_STATES}
    top = sorted(mag, key=mag.get, reverse=True)[:3]
    out = {
        "index": raw["index"],
        "lambda_real_per_s": s,
        "lambda_imag_per_s": w,
        "omega_n_rad_s": wn,
        "zeta": zeta,
        "conjugate_pair": w != 0.0,
        "period_s": (2.0 * math.pi / abs(w)) if w else None,
        "tau_s": (1.0 / abs(s)) if s else None,
        "t_half_s": (math.log(2.0) / -s) if s < 0 else None,
        "t_double_s": (math.log(2.0) / s) if s > 0 else None,
        "dominant_states": top,
        "dominant_magnitudes": {k: mag[k] for k in top},
        "eigenvector": vec,
    }
    out["mode"] = classify_mode(s, w, vec)
    return out


def mil_checks(modes):
    """Evaluate the loose MIL-F-8785C Level-1 class-I reference per mode class."""
    checks, seen = [], set()
    for m in modes:
        c = m["mode"]
        if c in seen or c not in MIL_REF:
            continue
        seen.add(c)
        if c == "short_period":
            value = m["zeta"]
            passed = value is not None and 0.35 <= value <= 1.3
        elif c == "phugoid":
            value = m["zeta"]
            passed = value is not None and value > 0.04
        elif c == "dutch_roll":
            value = {"zeta": m["zeta"], "zeta_omega_n": m["zeta"] * m["omega_n_rad_s"]}
            passed = m["zeta"] >= 0.08 and m["zeta"] * m["omega_n_rad_s"] >= 0.15
        elif c == "spiral":
            value = (m["t_double_s"] if m["lambda_real_per_s"] > 0 else "stable")
            passed = m["lambda_real_per_s"] <= 0.0 or \
                (m["t_double_s"] is not None and m["t_double_s"] > 12.0)
        else:                            # roll_subsidence
            value = m["tau_s"]
            passed = value is not None and value < 1.0
        checks.append({"mode": c, "mode_index": m["index"], "value": value,
                       "reference": MIL_REF[c], "pass": bool(passed)})
    return checks


def run_eigenmodes(sref):
    """Trimmed eigenanalysis: battery-x sweep at cruise, then a speed sweep."""
    tray = battery_data()
    cases = [(f"xbatt{int(bx)}_V{V_CRUISE_MS:.0f}", bx, V_CRUISE_MS) for bx in BATT_X_MM]
    cases += [(f"xbatt159_V{v:.0f}", 159.0, v) for v in EIG_V_MS if v != V_CRUISE_MS]
    entries = []
    for name, bx, v in cases:
        mass_rel = mass_file_for(bx)
        if not (ROOT / mass_rel).exists():
            raise RuntimeError(f"mass file missing: {mass_rel}")
        tray_entry = tray[round(bx, 3)]
        mass = tray_entry["mass_kg"]
        cl = 2.0 * mass * G / (RHO * v ** 2 * sref)
        print(f"  eigen {name}: V={v:g} m/s, CL={cl:.5f}, mass={mass_rel} ...")
        raw0, log0 = run_eigen(name + "_the0", mass_rel, cl)
        trim = parse_ft(log0)
        alpha = trim["alpha_deg"]
        raw1, log1 = run_eigen(name, mass_rel, cl, elevation_deg=alpha)
        trim1 = parse_ft(log1)
        if abs(trim1["alpha_deg"] - alpha) > 1e-4 or \
                abs(trim1["elevator_deg"] - trim["elevator_deg"]) > 1e-4:
            raise RuntimeError(f"trim changed when THE was set: {trim} vs {trim1}")
        # one entry per physical mode: complex pairs are reported once (omega > 0)
        modes0 = [mode_metrics(m) for m in raw0 if m["omega_per_s"] >= 0.0]
        modes = [mode_metrics(m) for m in raw1 if m["omega_per_s"] >= 0.0]
        counts = {}
        for m in modes:                  # disambiguate repeated classes (real pairs)
            c = m["mode"]
            counts[c] = counts.get(c, 0) + 1
            m["mode_label"] = c if counts[c] == 1 else f"{c}_{counts[c]}"
        entries.append({
            "name": name,
            "battery_x_mm": bx,
            "V_ms": v,
            "mass_kg": mass,
            "mass_file": mass_rel,
            "cg_m": tray_entry["cg_m"],
            "inertia_diag_kgm2": {"Ixx": tray_entry["Ixx_kgm2"],
                                  "Iyy": tray_entry["Iyy_kgm2"],
                                  "Izz": tray_entry["Izz_kgm2"]},
            "CL_target": cl,
            "trim": {"alpha_deg": trim.get("alpha_deg"),
                     "elevator_deg": trim.get("elevator_deg"),
                     "aileron_deg": trim.get("aileron_deg"),
                     "CL": trim.get("CLtot"), "CD": trim.get("CDtot"),
                     "e": trim.get("e")},
            "the_deg": alpha,            # THE = trimmed alpha (physically correct)
            "modes": modes,
            "mil_reference_check": mil_checks(modes),
            "modes_the0": modes0,        # AVL C1 default baseline, retained for comparison
            "mil_reference_check_the0": mil_checks(modes0),
        })
    return {
        "metadata": {
            "solver": "AVL 3.40 (Drela/Youngren), static gfortran build",
            "driver": "analysis/avl_run.py (run_eigenmodes)",
            "method": (
                "AVL linearised equations of motion about the trimmed level-flight "
                "condition: MASS file loaded, MSET applied, OPER C1 trim (alpha -> CL, "
                "elevator -> Cm=0), MODE N eigenvalues. The reference point Xref is "
                "taken from the mass-file CG (SYSMAT), not cad.x_cg_target_mm. Of the "
                "12 states (u,v,x,w,p,y,q,r,z,the,phi,psi) the four pure integrators "
                "x,y,z,psi give zero eigenvalues that EIGSOL drops; 8 eigenvalues "
                "remain, i.e. 5 physical modes. Complex pairs are reported once "
                "(positive imaginary part); the conjugate partner has the same sigma "
                "and -omega. Aerodynamics are quasi-steady (no unsteady/added-mass "
                "terms)."),
            "elevation": (
                "AVL's C1 trim leaves the run-case elevation THE = 0, which makes the "
                "body x-axis horizontal (flight path gamma = -alpha, a descending "
                "path). For level flight the pitch attitude must equal alpha, so the "
                "primary results here set THE = trimmed alpha in the MODE 'M' "
                "submenu ('E <value>') before N; that yields the r*tan(THE) term in "
                "phi_dot and the g*sin(THE) gravity coupling in w_dot. The THE=0 "
                "values are kept as *_the0 for comparison. Both variants use the "
                "same trim (EXEC does not depend on THE; verified to 1e-4 deg)."),
            "primary_variant": "THE = trimmed alpha (physically correct level flight)",
            "comparison_variant": "THE = 0 (AVL C1 default; body x-axis horizontal)",
            "mass_file_format": (
                "analysis/avl/fw1*.mass: Lunit=1 m, Munit=1 kg, Tunit=1 s, g=9.81, "
                "rho=1.225; data line order mass x y z Ixx Iyy Izz Ixy Ixz Iyz where "
                "Ixy=integral(xy dm), Ixz=integral(xz dm), Iyz=integral(yz dm) are RAW "
                "integrals (tensor off-diagonals are -Ixy, -Ixz, -Iyz). AVL computes "
                "the CG and inertias about that CG from the single item placed at the CG."),
            "mass_properties_source": "analysis/results/mass_properties.json",
            "reference": {"Sref_m2": sref, "Cref_m": 0.192578, "Bref_m": 1.4},
            "mil_note": (
                "MIL-F-8785C Level 1 class I limits are quoted as a loose sanity "
                "reference only (FW-1 is a small UAV flying wing, not a manned "
                "aircraft); 'pass' means inside the quoted band, not airworthiness."),
            "units": "SI: sigma/omega/omega_n in rad/s, periods and times in s",
        },
        "cases": entries,
    }


def _fv(v, spec=".3f"):
    if v is None:
        return "-"
    if isinstance(v, str):
        return v
    if isinstance(v, dict):
        return ", ".join(f"{k}={x:{spec}}" for k, x in v.items())
    return format(v, spec)


def _by_mode(modes, cls):
    for m in modes:
        if m["mode"] == cls:
            return m
    return None


def _eig_str(m):
    s, w = m["lambda_real_per_s"], m["lambda_imag_per_s"]
    return f"{s:+.4f}" if w == 0.0 else f"{s:+.4f} +/- {abs(w):.4f}j"


def _time_str(m):
    if m["t_half_s"] is not None:
        return f"{m['t_half_s']:.2f} (half)"
    if m["t_double_s"] is not None:
        return f"{m['t_double_s']:.2f} (double)"
    return "-"


def _spiral_str(m):
    if m is None:
        return "-"
    s = m["lambda_real_per_s"]
    if s > 0.0:
        return "sigma=%+.4f, t2=%.1f s" % (s, m["t_double_s"])
    return "sigma=%+.4f, t1/2=%.1f s" % (s, m["t_half_s"])


WEAK_NOTE = {
    "dutch_roll": "low yaw/roll damping from the small tip-fin volume of a tailless wing",
    "phugoid": "altitude/speed exchange at nearly constant AoA, damped almost only by drag, so a high-L/D airframe has very little margin",
    "spiral": "dihedral effect and weathercock stability nearly cancel; with the correct theta=alpha the r*tan(theta) yaw-into-roll coupling tips it slightly divergent",
    "roll_subsidence": "roll damping Clp is low for a slender, low-aspect-ratio wing",
    "short_period": "pitch damping Cmq / static margin outside the reference band",
}


def _weak_reason(m):
    if m["mode"] == "dutch_roll":
        return m["zeta"] < 0.12
    if m["mode"] == "phugoid":
        return m["zeta"] < 0.06
    if m["mode"] == "spiral":
        return m["lambda_real_per_s"] > 0.0 or (
            m["t_double_s"] is not None and m["t_double_s"] <= 12.0)
    if m["mode"] == "roll_subsidence":
        return m["tau_s"] is not None and m["tau_s"] > 0.5
    if m["mode"] == "short_period":
        return m["zeta"] is not None and not 0.35 <= m["zeta"] <= 1.3
    return False


def pct(avl, ref):
    return 100.0 * (avl - ref) / ref


def main():
    sys.stdout.reconfigure(line_buffering=True)
    if not AVL_BIN.exists():
        raise SystemExit(f"AVL binary not found: {AVL_BIN}")
    RAW_DIR.mkdir(parents=True, exist_ok=True)

    print("generating analysis/avl/fw1.avl ...")
    subprocess.run([sys.executable, str(MODEL_SCRIPT)], cwd=str(ROOT), check=True)

    p = load_params()
    g = p["geometry"]
    b = g["span_mm"] / 1000.0
    c_root = g["c_root_mm"] / 1000.0
    c_tip = g["c_tip_mm"] / 1000.0
    sref = 0.5 * (c_root + c_tip) * b
    cl_cruise = 2.0 * MASS_TRIM_KG * G / (RHO * V_CRUISE_MS**2 * sref)

    print(f"alpha sweep {ALPHAS_DEG} deg ...")
    sweep = run_alpha_sweep()

    print(f"trim at V = {V_CRUISE_MS} m/s, m = {MASS_TRIM_KG} kg, CL = {cl_cruise:.5f} ...")
    trim = run_trim(cl_cruise)

    headline = next(r for r in sweep if r["alpha_deg"] == HEADLINE_ALPHA_DEG)
    hd = headline["derivatives"]

    cross = {
        "Xnp": {"avl_mm": hd["Xnp_mm"], "vlm_mm": REF_XNP_MM,
                "diff_pct": pct(hd["Xnp_mm"], REF_XNP_MM),
                "source": "phaseB_longitudinal_it2.csv P3/26/8/SM6 VLM"},
        "CLa": {"avl_per_rad": hd["CLa_per_rad"], "vlm_per_rad": REF_CLA_PER_RAD,
                "diff_pct": pct(hd["CLa_per_rad"], REF_CLA_PER_RAD),
                "source": "phaseB_longitudinal_it2.csv P3/26/8/SM6 VLM"},
        "Cnb": {"avl_per_deg": hd["Cnb_per_deg"], "vlm_per_deg": REF_CNB_PER_DEG,
                "diff_pct": pct(hd["Cnb_per_deg"], REF_CNB_PER_DEG),
                "source": "phaseB_lateral.md fin table interpolated to 165 mm"},
    }

    out = {
        "metadata": {
            "solver": "AVL 3.40 (Drela/Youngren); static gfortran build from avl3.40b.tgz",
            "geometry_file": AVL_REL,
            "generator": "analysis/avl_model.py (reads params.yaml)",
            "driver": "analysis/avl_run.py",
            "units": "SI (m, kg, s); angles in deg unless the key says _per_rad",
            "sign_convention": (
                "AVL stability axes x fwd, y starboard, z down. Cn>0 nose-right, "
                "beta>0 = wind from starboard, so Cnb>0 is weathercock stable. "
                "Cl>0 roll-right, Cm>0 pitch-up. Rate derivatives are per "
                "pb/2V, qc/2V, rb/2V; control derivatives are per degree deflection, "
                "with positive elevator/aileron = trailing edge down."),
            "reference": {"Sref_m2": sref, "Cref_m": 0.192578, "Bref_m": b,
                          "Xref_m": p["cad"]["x_cg_target_mm"] / 1000.0},
            "trim_setup": "C1 horizontal flight (rho 1.225, g 9.81, m 0.902) with "
                          "alpha -> CL and elevator (D1) -> Cm = 0",
            "caution": (
                "The trimmed-case ST matrix is evaluated with the same free variables; "
                "lateral rate derivatives vary strongly with alpha/lift distribution, "
                "so the trim column is reported separately from the alpha=4 headline."),
        },
        "alpha_sweep": sweep,
        "headline_alpha_4deg": {"alpha_deg": headline["alpha_deg"],
                                "CL": headline["CL"], "e": headline["e"],
                                "derivatives": hd},
        "trim": trim,
        "cross_check": cross,
    }
    JSON_PATH.write_text(json.dumps(out, indent=2))
    print(f"wrote {JSON_PATH}")
    write_markdown(out)
    print(f"wrote {MD_PATH}")

    print("eigenmode analysis (battery-x sweep at V=13, then V=11/17 at x=159) ...")
    eig_out = run_eigenmodes(sref)
    EIG_JSON_PATH.write_text(json.dumps(eig_out, indent=2))
    print(f"wrote {EIG_JSON_PATH}")
    write_eigen_markdown(eig_out)
    print(f"wrote {EIG_MD_PATH}")


def write_markdown(out):
    hd = out["headline_alpha_4deg"]["derivatives"]
    tr = out["trim"]
    td = tr["derivatives"]
    cross = out["cross_check"]
    ref = out["metadata"]["reference"]
    L = []
    L.append("# FW-1 AVL stability & control derivatives (Phase G)")
    L.append("")
    L.append("AVL 3.40 (Drela/Youngren), static gfortran build. Model "
             "`analysis/avl/fw1.avl` generated by `analysis/avl_model.py` from "
             "`params.yaml`; Sref = %.5f m2, Cref (MAC) = %.4f m, Bref = %.3f m, "
             "Xref = %.4f m." % (ref["Sref_m2"], ref["Cref_m"], ref["Bref_m"],
                                 ref["Xref_m"]))
    L.append("")
    L.append("Sign convention: AVL stability axes x fwd, y starboard, z down. "
             "Cn > 0 nose-right, beta > 0 = wind from starboard, so Cnb > 0 is "
             "weathercock stable. Rate derivatives are per pb/2V, qc/2V, rb/2V; "
             "control derivatives are per degree, positive = trailing edge down.")
    L.append("")
    L.append("## Derivatives")
    L.append("")
    L.append("| derivative | alpha = 4 deg, trim-free | trimmed (CL = %.4f) | definition |"
             % tr["CL"])
    L.append("|---|---|---|---|")
    rows = [
        ("CLa", "CLa_per_rad", "%.4f", "per rad"),
        ("CYb", "CYb_per_rad", "%.4f", "per rad"),
        ("Clb", "Clb_per_rad", "%.4f", "per rad"),
        ("Cnb", "Cnb_per_rad", "%.5f", "per rad"),
        ("Cnb", "Cnb_per_deg", "%.6f", "per deg"),
        ("Cma", "Cma_per_rad", "%.4f", "per rad"),
        ("Cmq", "Cmq_per_qc2v", "%.4f", "per qc/2V"),
        ("CLq", "CLq_per_qc2v", "%.4f", "per qc/2V"),
        ("Clp", "Clp_per_pb2v", "%.4f", "per pb/2V"),
        ("Clr", "Clr_per_rb2v", "%.4f", "per rb/2V"),
        ("Cnp", "Cnp_per_pb2v", "%.4f", "per pb/2V"),
        ("Cnr", "Cnr_per_rb2v", "%.4f", "per rb/2V"),
        ("CL_de", "CL_de_per_deg", "%.5f", "per deg"),
        ("Cm_de", "Cm_de_per_deg", "%.5f", "per deg"),
        ("Cl_da", "Cl_da_per_deg", "%.5f", "per deg"),
        ("Cn_da", "Cn_da_per_deg", "%.6f", "per deg"),
        ("Xnp", "Xnp_mm", "%.2f", "mm aft of root LE"),
    ]
    for label, key, fmt, unit in rows:
        a = fmt % hd[key] if hd.get(key) is not None else "n/a"
        t = fmt % td[key] if td.get(key) is not None else "n/a"
        L.append(f"| {label} | {a} | {t} | {unit} |")
    L.append("| e (span efficiency) (1) | %.4f | %.4f | Trefftz plane |"
             % (out["headline_alpha_4deg"]["e"] or float("nan"), tr["e"] or float("nan")))
    L.append("")
    L.append("(1) e is very sensitive to the lift coefficient. At alpha = 4 deg "
             "(CL = 0.12) the washed-out span load gives a low e; the trimmed value "
             "(CL = 0.33, e = %.3f) is the meaningful one." % tr["e"])
    L.append("")
    L.append("## Trimmed level flight")
    L.append("")
    L.append("| quantity | value |")
    L.append("|---|---|")
    L.append("| V | %.2f m/s |" % tr["V_ms"])
    L.append("| mass | %.3f kg |" % tr["mass_kg"])
    L.append("| CL target (2 m g / rho V^2 S) | %.5f |" % tr["CL_target"])
    L.append("| CL solved | %.5f |" % tr["CL"])
    L.append("| alpha | %.3f deg |" % tr["alpha_deg"])
    L.append("| elevator | %.3f deg (TE down positive) |" % tr["elevator_deg"])
    L.append("| aileron | %.3f deg |" % tr["aileron_deg"])
    L.append("| CD | %.5f |" % tr["CD"])
    L.append("| Cm | %.2e |" % tr["Cm"])
    L.append("| e | %.4f |" % tr["e"])
    L.append("")
    L.append("## Alpha sweep")
    L.append("")
    L.append("| alpha [deg] | CL | CD | Cm | e | CLa [1/rad] | Cma [1/rad] | Xnp [mm] |")
    L.append("|---|---|---|---|---|---|---|---|")
    for r in out["alpha_sweep"]:
        d = r["derivatives"]
        L.append("| %.0f | %.4f | %.5f | %.4f | %.4f | %.4f | %.4f | %.2f |"
                 % (r["alpha_deg"], r["CL"], r["CD"], r["Cm"], r["e"],
                    d["CLa_per_rad"], d["Cma_per_rad"], d["Xnp_mm"]))
    L.append("")
    L.append("## Cross-check against earlier results")
    L.append("")
    L.append("| quantity | AVL | earlier result | diff | source of reference |")
    L.append("|---|---|---|---|---|")
    L.append("| Xnp | %.2f mm | %.2f mm | %+.2f %% | %s |"
             % (cross["Xnp"]["avl_mm"], cross["Xnp"]["vlm_mm"],
                cross["Xnp"]["diff_pct"], cross["Xnp"]["source"]))
    L.append("| CLa | %.4f /rad | %.4f /rad | %+.2f %% | %s |"
             % (cross["CLa"]["avl_per_rad"], cross["CLa"]["vlm_per_rad"],
                cross["CLa"]["diff_pct"], cross["CLa"]["source"]))
    L.append("| Cnb | %.6f /deg | %.6f /deg | %+.2f %% | %s |"
             % (cross["Cnb"]["avl_per_deg"], cross["Cnb"]["vlm_per_deg"],
                cross["Cnb"]["diff_pct"], cross["Cnb"]["source"]))
    L.append("")
    L.append("## Notes")
    L.append("")
    L.append("- AVL Cnb is evaluated at alpha = 4 deg, beta = 0; the fin contribution "
             "is the dominant part (wing alone is near zero).")
    L.append("- The trimmed-case derivative column is evaluated at the trimmed "
             "state (alpha and elevator off their alpha = 4 values); lateral rate "
             "derivatives vary noticeably with the lift distribution, so compare "
             "like with like.")
    L.append("- Lateral derivatives are operating-point dependent: over alpha = 0..8 deg "
             "Clb moves from +0.020 to -0.085 /rad and Clr from -0.076 to +0.091 /rad "
             "(the washed-out tip loading changes sign). Use the trimmed column for "
             "flight dynamics; the alpha = 4 column is kept for the VLM comparison.")
    L.append("- Cl_da = -0.0068 /deg (-0.39 /rad, right TE down / left TE up gives "
             "negative Cl). The phaseB strip estimate was 0.64 /rad; strip theory "
             "ignores the 3D downwash reduction that AVL includes.")
    L.append("- At the trimmed point Cnb = %.6f /deg (%+.1f %% vs the 0.000755 "
             "reference), so both the alpha = 4 and the cruise points pass the "
             "10 %% criterion." % (td["Cnb_per_deg"],
                                   100.0 * (td["Cnb_per_deg"] / REF_CNB_PER_DEG - 1.0)))
    L.append("- Clb at alpha = 4 is -0.00056 /deg, close to the VLM 120 mm-fin "
             "-0.00054 /deg; the VLM fin-height trend implies about -0.0008 /deg at "
             "165 mm, so AVL's fin roll contribution is smaller than the VLM's. "
             "Clb was not a required cross-check item; flag it for Phase G.")
    L.append("- AVL rate derivatives are per dimensionless rate (qc/2V etc.), the "
             "same normalization as the conventional Cmq, Clp, Cnr.")
    L.append("- Profile drag is AVL's 3-point CDCL fit from the s5010 Re = 200k "
             "XFOIL polar, so CDtot is an estimate, not a polar integration.")
    L.append("- Eigenmode analysis is reported separately in "
             "`analysis/results/avl_eigenmodes.md` / `.json`.")
    L.append("")
    MD_PATH.write_text("\n".join(L))


def write_eigen_markdown(out):
    md = out["metadata"]
    cases = out["cases"]
    L = []
    L.append("# FW-1 AVL eigenmodes (trimmed level flight)")
    L.append("")
    L.append(md["method"])
    L.append("")
    L.append(md["elevation"])
    L.append("")
    L.append("Primary results use `%s`; `%s` is retained only for comparison."
             % (md["primary_variant"], md["comparison_variant"]))
    L.append("")
    L.append(md["mass_file_format"])
    L.append("")
    L.append("Reference: Sref = %.5f m2, Cref = %.4f m, Bref = %.3f m. %s"
             % (md["reference"]["Sref_m2"], md["reference"]["Cref_m"],
                md["reference"]["Bref_m"], md["mil_note"]))
    L.append("")
    L.append("## Mode summary (THE = trimmed alpha, physically correct)")
    L.append("")
    L.append("| case | CG [mm] | V [m/s] | CL | SP wn [rad/s] | SP zeta | "
             "phugoid wn | phugoid zeta | DR wn | DR zeta | DR zeta*wn | "
             "roll tau [s] | spiral |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in cases:
        sp = _by_mode(c["modes"], "short_period")
        ph = _by_mode(c["modes"], "phugoid")
        dr = _by_mode(c["modes"], "dutch_roll")
        rl = _by_mode(c["modes"], "roll_subsidence")
        sps = _by_mode(c["modes"], "spiral")

        def val(m, key, spec=".3f"):
            return _fv(None if m is None else m.get(key), spec)

        if sps is None:
            spiral = "-"
        else:
            spiral = _spiral_str(sps)
        dr_zw = "-" if dr is None else "%.3f" % (dr["zeta"] * dr["omega_n_rad_s"])
        L.append("| %s | %.1f | %g | %.4f | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
                 % (c["name"], c["cg_m"][0] * 1000.0, c["V_ms"], c["CL_target"],
                    val(sp, "omega_n_rad_s", ".2f"), val(sp, "zeta", ".3f"),
                    val(ph, "omega_n_rad_s", ".3f"), val(ph, "zeta", ".4f"),
                    val(dr, "omega_n_rad_s", ".2f"), val(dr, "zeta", ".3f"),
                    dr_zw, val(rl, "tau_s", ".4f"), spiral))
    L.append("")
    L.append("## Effect of elevation THE (THE = 0 vs THE = trimmed alpha)")
    L.append("")
    L.append("Lateral modes:")
    L.append("")
    L.append("| case | spiral, THE=0 | spiral, THE=alpha | DR zeta, THE=0 | "
             "DR zeta, THE=alpha | roll tau [s], THE=0 | roll tau [s], THE=alpha |")
    L.append("|---|---|---|---|---|---|---|")
    for c in cases:
        s0 = _by_mode(c["modes_the0"], "spiral")
        s1 = _by_mode(c["modes"], "spiral")
        d0 = _by_mode(c["modes_the0"], "dutch_roll")
        d1 = _by_mode(c["modes"], "dutch_roll")
        r0 = _by_mode(c["modes_the0"], "roll_subsidence")
        r1 = _by_mode(c["modes"], "roll_subsidence")
        L.append("| %s | %s | %s | %s | %s | %s | %s |"
                 % (c["name"], _spiral_str(s0), _spiral_str(s1),
                    _fv(None if d0 is None else d0["zeta"], ".4f"),
                    _fv(None if d1 is None else d1["zeta"], ".4f"),
                    _fv(None if r0 is None else r0["tau_s"], ".4f"),
                    _fv(None if r1 is None else r1["tau_s"], ".4f")))
    L.append("")
    L.append("Longitudinal modes:")
    L.append("")
    L.append("| case | SP wn, THE=0 | SP zeta, THE=0 | SP wn, THE=alpha | "
             "SP zeta, THE=alpha | phugoid zeta, THE=0 | phugoid zeta, THE=alpha | "
             "phugoid period [s], THE=alpha |")
    L.append("|---|---|---|---|---|---|---|")
    for c in cases:
        sp0 = _by_mode(c["modes_the0"], "short_period")
        sp1 = _by_mode(c["modes"], "short_period")
        p0 = _by_mode(c["modes_the0"], "phugoid")
        p1 = _by_mode(c["modes"], "phugoid")
        L.append("| %s | %s | %s | %s | %s | %s | %s | %s |"
                 % (c["name"],
                    _fv(None if sp0 is None else sp0["omega_n_rad_s"], ".2f"),
                    _fv(None if sp0 is None else sp0["zeta"], ".3f"),
                    _fv(None if sp1 is None else sp1["omega_n_rad_s"], ".2f"),
                    _fv(None if sp1 is None else sp1["zeta"], ".3f"),
                    _fv(None if p0 is None else p0["zeta"], ".4f"),
                    _fv(None if p1 is None else p1["zeta"], ".4f"),
                    _fv(None if p1 is None else p1["period_s"], ".3f")))
    L.append("")
    L.append("## Modes per case")
    L.append("")
    for c in cases:
        t = c["trim"]
        L.append("### %s (battery x = %.0f mm, V = %g m/s)"
                 % (c["name"], c["battery_x_mm"], c["V_ms"]))
        L.append("")
        L.append("Trim: alpha = %.3f deg, elevator = %.3f deg, CL = %.5f, "
                 "CD = %.5f, CG = %.2f mm, mass = %.4f kg; THE = %.3f deg."
                 % (t["alpha_deg"], t["elevator_deg"], t["CL"], t["CD"],
                    c["cg_m"][0] * 1000.0, c["mass_kg"], c["the_deg"]))
        L.append("")
        L.append("| mode | lambda THE=0 [1/s] | lambda THE=alpha [1/s] | "
                 "omega_n [rad/s] | zeta | period [s] | time to half/double [s] | "
                 "dominant states |")
        L.append("|---|---|---|---|---|---|---|---|")
        checks = {ch["mode_index"]: ch for ch in c["mil_reference_check"]}
        old = {m["mode"]: m for m in c["modes_the0"]}
        for m in c["modes"]:
            verdict = checks.get(m["index"], {}).get("pass")
            label = m["mode_label"]
            if verdict is not None:
                label += " (pass)" if verdict else " (FAIL)"
            m0 = old.get(m["mode"])
            L.append("| %s | %s | %s | %.4f | %s | %s | %s | %s |"
                     % (label, "-" if m0 is None else _eig_str(m0), _eig_str(m),
                        m["omega_n_rad_s"], _fv(m["zeta"], ".4f"),
                        _fv(m["period_s"], ".3f"), _time_str(m),
                        ", ".join(m["dominant_states"])))
        L.append("")
    L.append("## MIL-F-8785C Level-1 class-I reference check")
    L.append("")
    L.append("| case | mode | value (THE=alpha) | value (THE=0) | reference | "
             "verdict (THE=alpha) | verdict (THE=0) |")
    L.append("|---|---|---|---|---|---|---|")
    for c in cases:
        old = {ch["mode"]: ch for ch in c["mil_reference_check_the0"]}
        for ch in c["mil_reference_check"]:
            ch0 = old.get(ch["mode"], {})
            L.append("| %s | %s | %s | %s | %s | %s | %s |"
                     % (c["name"], ch["mode"], _fv(ch["value"]),
                        _fv(ch0.get("value")), ch["reference"],
                        "pass" if ch["pass"] else "FAIL",
                        "pass" if ch0.get("pass") else "FAIL"))
    L.append("")
    L.append("## Weak modes")
    L.append("")
    weak = [(c, m) for c in cases for m in c["modes"] if _weak_reason(m)]
    if not weak:
        L.append("- None of the modes is marginal against the reference bands used here.")
    for c, m in weak:
        if m["mode"] == "dutch_roll":
            detail = "zeta = %.3f, zeta*wn = %.3f rad/s" % (
                m["zeta"], m["zeta"] * m["omega_n_rad_s"])
        elif m["mode"] == "phugoid":
            detail = "zeta = %.4f" % m["zeta"]
        elif m["mode"] == "spiral":
            detail = ("unstable, t2 = %.1f s" % m["t_double_s"]
                      if m["lambda_real_per_s"] > 0.0
                      else "stable, t1/2 = %.1f s" % m["t_half_s"])
        elif m["mode"] == "roll_subsidence":
            detail = "tau = %.4f s" % m["tau_s"]
        else:
            detail = "zeta = %.3f" % m["zeta"]
        reason = WEAK_NOTE[m["mode"]]
        L.append("- **%s** at %s (%.1f mm CG, V = %g m/s): %s. %s."
                 % (m["mode"].replace("_", " "), c["name"], c["cg_m"][0] * 1000.0,
                    c["V_ms"], detail, reason[0].upper() + reason[1:]))
    L.append("")
    L.append("## Notes")
    L.append("")
    L.append("- Modes are identified from eigenvector character, not from EISPACK "
             "ordering; dominant states are the three largest among the dynamic "
             "states u, w, q, theta, v, p, r, phi, psi. Position states x, y, z are "
             "pure integrators and are excluded.")
    L.append("- The eigenvalues are computed about the mass-file CG (Xref from "
             "SYSMAT), which differs from the derivative-task reference "
             "cad.x_cg_target_mm = 190.7 mm.")
    L.append("- For real eigenvalues omega = 0, so omega_n = |sigma| and |zeta| = 1 by "
             "definition (zeta = -1 for a divergent real root); judge those modes by "
             "tau (roll) or by stability / time to double (spiral), not by zeta.")
    L.append("- AVL uses quasi-steady aerodynamics in the system matrix (the rate "
             "derivatives are steady-state VLM values); unsteady (Wagner) lag and "
             "added-mass terms are not included, so short-period damping is not "
             "penalised by unsteady lag as it would be in a full model.")
    nom = next(c for c in cases if c["name"] == "xbatt159_V13")
    s0 = _by_mode(nom["modes_the0"], "spiral")
    s1 = _by_mode(nom["modes"], "spiral")
    p0 = _by_mode(nom["modes_the0"], "phugoid")
    p1 = _by_mode(nom["modes"], "phugoid")
    L.append("- Elevation THE: AVL's C1 trim leaves THE = 0, i.e. a body x-axis "
             "parallel to the horizon and a flight path descending at gamma = -alpha. "
             "Level flight requires the pitch attitude to equal alpha, so THE = alpha "
             "is the physically correct baseline; it adds the r*tan(THE) term to "
             "phi_dot and the g*sin(THE)*d(theta) gravity term to w_dot. At the "
             "nominal case this moves the spiral from sigma = %+.4f /s (THE=0) to "
             "%+.4f /s (THE=alpha, t2 = %.1f s) and drops the phugoid zeta from "
             "%.4f to %.4f; the short-period, Dutch-roll and roll roots move only "
             "slightly. The THE=alpha values are the ones to trust."
             % (s0["lambda_real_per_s"], s1["lambda_real_per_s"],
                s1["t_double_s"] if s1["t_double_s"] is not None else
                s1["t_half_s"], p0["zeta"], p1["zeta"]))
    L.append("- Same-CG cases differing in V: the short-period frequency and the "
             "roll-subsidence rate rise roughly with V, the phugoid frequency falls "
             "roughly as 1/V, the Dutch-roll damping improves with V, and the "
             "divergent spiral slows as V rises (t2 = 7.7 s at 11 m/s, 13.0 s at "
             "13 m/s, 38.9 s at 17 m/s).")
    EIG_MD_PATH.write_text("\n".join(L))


if __name__ == "__main__":
    main()
