#!/usr/bin/env python3
"""
FW-1 Phase B -- longitudinal stability, trim, stall and CG budget.

For every planform in the grid (params.phaseB.candidates x sweep_le_deg_grid x
washout_deg_grid) this script computes:

  1. Trapezoidal planform geometry (c_r, c_t, AR, MAC, y_MAC, x_LE,MAC).
  2. Wing-alone VLM with the s5010 camber line (no elevon), alpha = -2..6 deg at
     V = 13 m/s. Linear regressions give CL_alpha, dCm/dCL and the neutral point
         x_np = x_ref - (dCm/dCL) * MAC,   x_ref = root LE, c_ref = MAC.
  3. CG targets x_cg = x_np - (SM/100) * MAC for SM = 6, 8 (target), 10 %.
  4. LiftingLine with NeuralFoil per section (model_size="large") and the elevon
     modelled as a ControlSurface (hinge at 0.75 c, symmetric):
       a. elevon at 0: bisection on alpha in [-4, 12] for Cm = 0 about x_cg.
          CL_trim0, V_trim0 = sqrt(2 m_nominal g / (rho S CL_trim0)).
       b. trimmed CL_max: for delta in {-20, -15, -10, -5, 0, +5} deg find the
          trim alpha and the spanwise stall ratio r(y) = cl(y)/cl_max_2D(Re(y)),
          cl_max_2D from the s5010 XFOIL polars interpolated linearly in log(Re)
          over Re = 70k/120k/200k/300k (clamped, Re < 70k flagged). The highest
          trimmed CL with max r <= 1 is refined by bisection on delta (0.5 deg).
          V_stall = sqrt(2 m_mtow g / (rho S CLmax_trim)).
  5. Cruise at V = v_cruise and m_nominal: delta_cruise and L/D, plus L/D with
     CD0_extra = 0.010 for pod + fins + roughness.
  6. CG budget: airframe mass from the Phase A mass model, component positions
     from params.phaseB.layout_x_mm, battery CG solved so the total CG equals
     x_cg at SM 8 % (and the SM 6..10 % range).

Sign conventions (verified in the installed AeroSandbox 4.2.10 source):
  * ControlSurface.deflection is downwards-positive (aerosandbox/geometry/
    wing.py, class ControlSurface docstring). Positive delta = trailing edge
    down = more lift and a more negative (nose-down) pitching moment.
    Nose-up control therefore uses NEGATIVE delta (TE up).
  * Body axes: x aft, y right, z up; Cm positive nose-up. x measured aft of the
    root leading edge.

Methods / settings:
  * VLM: s5010 airfoil (cambered thin surface), spanwise 24 / chordwise 10
    panels per half, wake aligned with the freestream (validated in
    analysis/vlm_validation.py), xyz_ref = root LE, c_ref = MAC.
  * LiftingLine: spanwise_resolution = 5 panels per section, sections at
    y/semispan = 0, 0.25, 0.45, 0.65, 0.95, 1.0; elevon control surfaces on
    the 0.25/0.45/0.65 sections (covering y/s = 0.25..0.95, params.phaseB.elevon),
    model_size = "large", wake aligned with the freestream.
  * Section lift coefficient from the LiftingLine solution:
        cl_i = 2 * Gamma_i / (V * c_i * cos^2(theta_i)),
    with cos(theta_i) the freestream component along the local chord direction
    (this reproduces the LLT's internal NeuralFoil section CL to ~0.006 mean).
  * Sweep is applied as LE sweep; twist is linear root 0 -> tip -washout, as
    implemented by AeroSandbox (about the leading edge; see limitations).

Runtime:
    .venv/bin/python analysis/phaseB_longitudinal.py --sanity   # one point
    .venv/bin/python analysis/phaseB_longitudinal.py            # full grid

Outputs (written by the default full-grid mode):
    analysis/results/phaseB_longitudinal.csv
    analysis/results/phaseB_longitudinal.md
    analysis/results/phaseB_spanwise.png
"""

import os

# Keep BLAS/OpenMP single-threaded; the script parallelizes over grid points and
# nested threading only causes oversubscription.
for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_var] = "1"

import argparse
import csv
import json
import math
import sys
import time
import traceback
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import yaml

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import aerosandbox as asb

ANALYSIS_DIR = Path(__file__).resolve().parent
ROOT = ANALYSIS_DIR.parent
RESULTS_DIR = ANALYSIS_DIR / "results"
PARAMS_PATH = ROOT / "params.yaml"
AIRFOIL_PATH = ANALYSIS_DIR / "airfoils" / "s5010.dat"
POLAR_DIR = RESULTS_DIR / "airfoil_polars"

sys.path.insert(0, str(ANALYSIS_DIR))
import phaseA_sizing as pa  # noqa: E402  (reuse the Phase A planform + mass model)

# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #
VLM_SPANWISE = 24            # per half; converged per analysis/vlm_validation.py
VLM_CHORDWISE = 10
VLM_VELOCITY = 13.0          # m/s (same as the Phase A VLM check)
VLM_ALPHAS = (-2.0, 0.0, 2.0, 4.0, 6.0)

LLT_VELOCITY = 13.0          # m/s, sets the section Reynolds number
LLT_SPANWISE_PER_SECTION = 5
LLT_MODEL_SIZE = "large"     # supported by AeroSandbox 4.2.10; reported in output
LLT_XSEC_FRACS = (0.0, 0.25, 0.45, 0.65, 0.95, 1.0)  # of semispan
LLT_ALIGN_WAKE = True

ALPHA_RANGE = (-4.0, 12.0)   # trim alpha bracket [deg]
TRIM_ITERS = 8               # bisection steps -> 0.0625 deg resolution
DELTA_GRID = (-20.0, -15.0, -10.0, -5.0, 0.0, 5.0)
DELTA_REFINE_TOL_DEG = 0.5
DELTA_REFINE_ITERS = 4
CRUISE_DELTA_ITERS = 7

RE_TABLE = np.array([70000.0, 120000.0, 200000.0, 300000.0])
RE_TABLE_LOG = np.log(RE_TABLE)

CD0_EXTRA = 0.010            # ASSUMPTION: pod + fins + surface roughness
BATTERY_LENGTH_M = 0.108     # params.components.battery.dims_mm[0]
LONG_NOSE_LIMIT_M = -0.120   # battery front ahead of this x needs a long nose
SPAR_X_FRACTION = 0.30       # ASSUMPTION: spar line at 30 % of local chord
SERVO_Y_FRACTION = 0.35      # params.phaseB.layout_x_mm servos (spanwise)

# ASSUMPTION: placement of the lumped allowances that have no explicit x in
# params.phaseB.layout_x_mm.
LINKAGE_AT_SERVO = True      # linkage/horns move with the servo
VTX_AT_CAMERA = True         # VTX + antenna placed at the camera station
ADHESIVE_AT_AIRFRAME_CENTROID = True

# --------------------------------------------------------------------------- #
# Iteration 2 settings (--it2): relaxed brackets, hard -20 deg elevon limit
# --------------------------------------------------------------------------- #
IT2_CANDIDATES = ("P2", "P3")             # params.phaseB.candidates subset
IT2_SWEEPS = (26.0, 28.0, 30.0, 32.0)     # LE sweep [deg]
IT2_WASHOUTS = (4.0, 5.0, 6.0, 7.0, 8.0)  # washout [deg]
IT2_SMS = (5.0, 6.0, 8.0)                 # static margin [% MAC]
IT2_ALPHA_RANGE = (-4.0, 18.0)            # trim alpha bracket [deg]
IT2_DELTA_GRID = (-25.0, -20.0, -15.0, -10.0, -5.0, 0.0, 5.0, 10.0)
IT2_DELTA_HARD_MIN = -20.0                # design limit (pitch_up = 20 deg)
IT2_DELTA_INFO_ONLY = -25.0               # reported for information only
IT2_SPANWISE_PER_SECTION = 8              # 48 panels per half
IT2_TARGET_CLS = (0.20, 0.31, 0.50)       # fast / cruise / slow
IT2_NEG_CHECK_CL = 0.15                   # tip negative-stall check
IT2_NEG_CHECK_RATIO = 0.8
IT2_AUTHORITY_MIN_DEG = 5.0
IT2_VSTALL_REQ_MS = 9.5                   # strict requirement
IT2_VSTALL_RELAXED_MS = 10.5              # relaxed target reported alongside
IT2_STALL_ONSET_MAX_Y_OVER_S = 0.5
IT2_CRUISE_DELTA_MAX_DEG = 5.0
POD_INNER_HEIGHT_MM = 26.0                # battery 22 mm + clearance (given)
POD_SHELL_MM = 1.2                        # pod wall each side (given)
IT2_PLOT_SWEEP = 30.0                     # spanwise plot: sweep
IT2_PLOT_WASHOUTS = (4.0, 6.0, 8.0)       # spanwise plot: washout values
IT2_PLOT_SM = 8.0                         # spanwise plot: static margin

_trapz = getattr(np, "trapezoid", None)
if _trapz is None:  # pragma: no cover - NumPy < 2
    _trapz = np.trapz


# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #
def load_params():
    with open(PARAMS_PATH) as f:
        return yaml.safe_load(f)


def load_airfoil():
    coords = np.loadtxt(AIRFOIL_PATH, skiprows=1)
    return asb.Airfoil(name="s5010", coordinates=coords)


def load_clmax_table():
    """cl_max of the s5010 XFOIL polars at the four tabulated Reynolds numbers."""
    values = []
    for Re in RE_TABLE:
        path = POLAR_DIR / f"s5010_Re{int(Re)}.csv"
        data = np.genfromtxt(path, delimiter=",", names=True)
        values.append(float(np.max(data["cl"])))
    return np.array(values)


def load_clmin_table():
    """Most negative converged cl of the s5010 polars (iteration 2)."""
    values = []
    for Re in RE_TABLE:
        path = POLAR_DIR / f"s5010_Re{int(Re)}.csv"
        data = np.genfromtxt(path, delimiter=",", names=True)
        values.append(float(np.min(data["cl"])))  # negative
    return np.array(values)


def clmin_2d(Re, table):
    """Log-Re interpolation of the most negative cl, clamped to the table ends."""
    Re_arr = np.atleast_1d(np.asarray(Re, dtype=float))
    cl = np.interp(np.log(np.maximum(Re_arr, 1.0)), RE_TABLE_LOG, table)
    return cl, Re_arr < RE_TABLE[0]


def airfoil_thickness_norm(coords):
    """Return (x_upper, y_upper, x_lower, y_lower) with increasing x."""
    x = np.asarray(coords)[:, 0]
    y = np.asarray(coords)[:, 1]
    i_le = int(np.argmin(x))
    xu = x[: i_le + 1][::-1]
    yu = y[: i_le + 1][::-1]
    xl = x[i_le:]
    yl = y[i_le:]
    return xu, yu, xl, yl


def thickness_at_x(x_norm, branches):
    """Local thickness / chord at normalized chordwise position x/c."""
    xu, yu, xl, yl = branches
    return np.interp(x_norm, xu, yu) - np.interp(x_norm, xl, yl)


def clmax_2d(Re, table):
    """Linear interpolation of cl_max in log(Re), clamped to the table ends."""
    Re_arr = np.atleast_1d(np.asarray(Re, dtype=float))
    cl = np.interp(np.log(np.maximum(Re_arr, 1.0)), RE_TABLE_LOG, table)
    return cl, Re_arr < RE_TABLE[0]


def sc(x):
    """Scalar float from a possibly 1-element AeroSandbox array."""
    return float(np.asarray(x).reshape(-1)[0])


def finite(x):
    return isinstance(x, (int, float)) and math.isfinite(float(x))


def fmt(x, nd=2):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if not math.isfinite(v):
        return "nan"
    return f"{v:.{nd}f}"


def plain(x):
    """Convert numpy scalars to plain Python types for CSV output."""
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


# --------------------------------------------------------------------------- #
# Geometry
# --------------------------------------------------------------------------- #
def geometry(cand_key, cand, sweep_le_deg, washout_deg):
    b = float(cand["span_m"])
    S = float(cand["S_m2"])
    taper = float(cand["taper"])
    g = pa.planform(b, S, taper, sweep_le_deg)
    g.update(
        candidate=cand_key,
        span_m=b,
        semispan_m=0.5 * b,
        S_m2=S,
        taper=taper,
        sweep_le_deg=float(sweep_le_deg),
        washout_deg=float(washout_deg),
        tan_sweep=math.tan(math.radians(sweep_le_deg)),
    )
    return g


def chord_at(geo, f):
    return geo["c_root_m"] + (geo["c_tip_m"] - geo["c_root_m"]) * f


def x_le_at(geo, f):
    return f * geo["semispan_m"] * geo["tan_sweep"]


def twist_at(geo, f):
    return -geo["washout_deg"] * f


# --------------------------------------------------------------------------- #
# VLM (wing alone, cambered s5010, no elevon)
# --------------------------------------------------------------------------- #
def make_vlm_airplane(geo, airfoil):
    wing = asb.Wing(
        name="fw1_wing_vlm",
        symmetric=True,
        xsecs=[
            asb.WingXSec(
                xyz_le=[0.0, 0.0, 0.0],
                chord=geo["c_root_m"],
                twist=0.0,
                airfoil=airfoil,
            ),
            asb.WingXSec(
                xyz_le=[
                    geo["semispan_m"] * geo["tan_sweep"],
                    geo["semispan_m"],
                    0.0,
                ],
                chord=geo["c_tip_m"],
                twist=-geo["washout_deg"],
                airfoil=airfoil,
            ),
        ],
    )
    return asb.Airplane(
        name=f"fw1_{geo['candidate']}_vlm",
        xyz_ref=[0.0, 0.0, 0.0],
        wings=[wing],
        s_ref=geo["S_m2"],
        c_ref=geo["mac_m"],
        b_ref=geo["span_m"],
    )


def run_vlm(geo, airfoil):
    airplane = make_vlm_airplane(geo, airfoil)
    cl, cm, cd = [], [], []
    for alpha_deg in VLM_ALPHAS:
        op = asb.OperatingPoint(velocity=VLM_VELOCITY, alpha=alpha_deg)
        vlm = asb.VortexLatticeMethod(
            airplane=airplane,
            op_point=op,
            xyz_ref=[0.0, 0.0, 0.0],
            spanwise_resolution=VLM_SPANWISE,
            chordwise_resolution=VLM_CHORDWISE,
            align_trailing_vortices_with_wind=True,
        )
        res = vlm.run()
        cl.append(sc(res["CL"]))
        cm.append(sc(res["Cm"]))
        cd.append(sc(res["CD"]))
    alpha_rad = np.radians(np.array(VLM_ALPHAS))
    cl_a = np.array(cl)
    cm_a = np.array(cm)
    cl_alpha = float(np.polyfit(alpha_rad, cl_a, 1)[0])
    dcm_dcl = float(np.polyfit(cl_a, cm_a, 1)[0])
    x_np = -dcm_dcl * geo["mac_m"]          # x_ref = root LE
    cm_np = float(np.mean(cm_a - dcm_dcl * cl_a))
    # Cm slope about the CG is only needed for the sanity report; the VLM moment
    # transfer is Cm(x_cg) = Cm(root LE) - (x_cg / MAC) * CL.
    return dict(
        CL=cl_a,
        Cm=cm_a,
        CD=np.array(cd),
        CL_alpha_per_rad=cl_alpha,
        dCm_dCL=dcm_dcl,
        x_np_m=x_np,
        Cm_about_np=cm_np,
    )


# --------------------------------------------------------------------------- #
# LiftingLine (NeuralFoil per section, elevon as ControlSurface)
# --------------------------------------------------------------------------- #
def make_llt_airplane(geo, airfoil, delta_deg, x_ref):
    xsecs = []
    for f in LLT_XSEC_FRACS:
        control_surfaces = []
        if 0.25 - 1e-9 <= f <= 0.65 + 1e-9:  # elevon from 0.25 to 0.95 semispan
            control_surfaces = [
                asb.ControlSurface(
                    name="elevon",
                    symmetric=True,
                    deflection=delta_deg,
                    hinge_point=1.0 - 0.25,  # params.phaseB.elevon.chord_frac = 0.25
                )
            ]
        xsecs.append(
            asb.WingXSec(
                xyz_le=[x_le_at(geo, f), f * geo["semispan_m"], 0.0],
                chord=chord_at(geo, f),
                twist=twist_at(geo, f),
                airfoil=airfoil,
                control_surfaces=control_surfaces,
            )
        )
    wing = asb.Wing(name="fw1_wing_llt", symmetric=True, xsecs=xsecs)
    return asb.Airplane(
        name=f"fw1_{geo['candidate']}_llt",
        xyz_ref=[x_ref, 0.0, 0.0],
        wings=[wing],
        s_ref=geo["S_m2"],
        c_ref=geo["mac_m"],
        b_ref=geo["span_m"],
    )


def llt_run(geo, airfoil, delta_deg, alpha_deg, x_ref,
            spanwise_resolution=LLT_SPANWISE_PER_SECTION):
    airplane = make_llt_airplane(geo, airfoil, delta_deg, x_ref)
    op = asb.OperatingPoint(velocity=LLT_VELOCITY, alpha=alpha_deg)
    ll = asb.LiftingLine(
        airplane=airplane,
        op_point=op,
        xyz_ref=[x_ref, 0.0, 0.0],
        model_size=LLT_MODEL_SIZE,
        spanwise_resolution=spanwise_resolution,
        align_trailing_vortices_with_wind=LLT_ALIGN_WAKE,
    )
    res = ll.run()
    return ll, res


def trim(geo, airfoil, delta_deg, x_cg, iters=TRIM_ITERS, alpha_range=ALPHA_RANGE,
         spanwise_resolution=LLT_SPANWISE_PER_SECTION):
    """Bisection on alpha in alpha_range for Cm = 0 about x_cg."""
    a_lo, a_hi = alpha_range
    ll_lo, r_lo = llt_run(geo, airfoil, delta_deg, a_lo, x_cg,
                          spanwise_resolution=spanwise_resolution)
    ll_hi, r_hi = llt_run(geo, airfoil, delta_deg, a_hi, x_cg,
                          spanwise_resolution=spanwise_resolution)
    cm_lo = sc(r_lo["Cm"])
    cm_hi = sc(r_hi["Cm"])

    if not (cm_lo > 0.0 > cm_hi):
        reason = (
            f"nose-down already at alpha={a_lo:.0f}"
            if cm_lo <= 0.0
            else f"still nose-up at alpha={a_hi:.0f} (trim outside bracket)"
            if cm_hi >= 0.0
            else "no sign change"
        )
        return dict(
            ok=False,
            reason=reason,
            alpha_deg=float("nan"),
            CL=float("nan"),
            Cm=float("nan"),
            CD=float("nan"),
            Cm_lo=cm_lo,
            Cm_hi=cm_hi,
            alpha_lo=a_lo,
            alpha_hi=a_hi,
            ll=None,
            res=None,
        )

    a_mid = 0.5 * (a_lo + a_hi)
    ll_mid, r_mid = llt_run(geo, airfoil, delta_deg, a_mid, x_cg,
                            spanwise_resolution=spanwise_resolution)
    for _ in range(iters):
        cm_mid = sc(r_mid["Cm"])
        if cm_mid > 0.0:
            a_lo = a_mid
        else:
            a_hi = a_mid
        a_mid = 0.5 * (a_lo + a_hi)
        ll_mid, r_mid = llt_run(geo, airfoil, delta_deg, a_mid, x_cg,
                                spanwise_resolution=spanwise_resolution)

    return dict(
        ok=True,
        reason="",
        alpha_deg=a_mid,
        CL=sc(r_mid["CL"]),
        Cm=sc(r_mid["Cm"]),
        CD=sc(r_mid["CD"]),
        Cm_lo=cm_lo,
        Cm_hi=cm_hi,
        alpha_lo=a_lo,
        alpha_hi=a_hi,
        ll=ll_mid,
        res=r_mid,
    )


def llt_neutral_point(geo, airfoil, spanwise_resolution=LLT_SPANWISE_PER_SECTION):
    """NP from the LiftingLine, same regression as the VLM (delta = 0)."""
    cl, cm = [], []
    for alpha_deg in VLM_ALPHAS:
        _, res = llt_run(geo, airfoil, 0.0, alpha_deg, 0.0,
                         spanwise_resolution=spanwise_resolution)
        cl.append(sc(res["CL"]))
        cm.append(sc(res["Cm"]))
    cl_a = np.array(cl)
    cm_a = np.array(cm)
    dcm_dcl = float(np.polyfit(cl_a, cm_a, 1)[0])
    x_np = -dcm_dcl * geo["mac_m"]
    cm_np = float(np.mean(cm_a - dcm_dcl * cl_a))
    return dict(
        x_np_m=x_np,
        dCm_dCL=dcm_dcl,
        Cm_about_np=cm_np,
        CL=cl_a,
        Cm=cm_a,
    )


# --------------------------------------------------------------------------- #
# Spanwise stall ratio
# --------------------------------------------------------------------------- #
def section_stall(geo, ll, V_trim, clmax_table, rho, mu):
    """r(y) = cl(y) / cl_max_2D(Re(y)) on the right half-wing."""
    if not finite(V_trim) or V_trim <= 0.0:
        return None
    y = np.asarray(ll.vortex_centers)[:, 1]
    mask = y > 1e-9
    gamma = np.asarray(ll.vortex_strengths).ravel()
    chords = np.asarray(ll.chords).ravel()
    cos_sweep = np.sum(
        np.asarray(ll.steady_freestream_direction) * -np.asarray(ll.local_forward_direction),
        axis=1,
    )
    cl = 2.0 * gamma / (V_trim * chords * cos_sweep**2)
    Re = rho * V_trim * chords / mu
    cl_max, below = clmax_2d(Re, clmax_table)
    r = cl / cl_max

    y_over_s = y[mask] / geo["semispan_m"]
    r_m = r[mask]
    idx = int(np.argmax(r_m))
    return dict(
        y_over_s=y_over_s,
        r=r_m,
        cl=cl[mask],
        Re=Re[mask],
        max_r=float(r_m[idx]),
        y_over_s_at_max=float(y_over_s[idx]),
        Re_min=float(np.min(Re[mask])),
        Re_below_70k=bool(np.any(below[mask])),
    )


def evaluate_delta(geo, airfoil, delta_deg, x_cg, clmax_table, params,
                   alpha_range=ALPHA_RANGE,
                   spanwise_resolution=LLT_SPANWISE_PER_SECTION,
                   stall_mass_kg=None):
    """Trim at one elevon deflection and the resulting spanwise stall ratio."""
    rho = float(params["env"]["rho_kgm3"])
    mu = float(params["env"]["mu_Pas"])
    g = float(params["env"]["g_ms2"])
    m_nom = float(params["phaseB"]["mass_nominal_kg"])
    m_for_v = m_nom if stall_mass_kg is None else float(stall_mass_kg)

    tr = trim(geo, airfoil, delta_deg, x_cg, alpha_range=alpha_range,
              spanwise_resolution=spanwise_resolution)
    out = dict(delta_deg=float(delta_deg), trim=tr, feasible=False,
               V_trim=float("nan"), stall=None, stall_reason="")
    if not tr["ok"]:
        out["stall_reason"] = tr["reason"]
        return out
    if not finite(tr["CL"]) or tr["CL"] <= 0.0:
        out["stall_reason"] = "trimmed CL <= 0"
        return out
    V_trim = math.sqrt(2.0 * m_for_v * g / (rho * geo["S_m2"] * tr["CL"]))
    out["V_trim"] = V_trim
    st = section_stall(geo, tr["ll"], V_trim, clmax_table, rho, mu)
    out["stall"] = st
    if st is None:
        out["stall_reason"] = "no spanwise solution"
        return out
    out["feasible"] = st["max_r"] <= 1.0
    if not out["feasible"]:
        out["stall_reason"] = "max r(y) > 1 (stall)"
    return out


def find_clmax(geo, airfoil, x_cg, clmax_table, params,
               delta_grid=DELTA_GRID, delta_hard_min=None,
               alpha_range=ALPHA_RANGE,
               spanwise_resolution=LLT_SPANWISE_PER_SECTION,
               stall_mass_kg=None):
    """Highest trimmed CL with max r(y) <= 1; refine delta by bisection.

    delta_hard_min (iteration 2): most negative deflection allowed for the
    CLmax search; more negative grid points are evaluated (for information)
    but cannot be selected.
    """
    results = {}
    for delta in delta_grid:
        results[delta] = evaluate_delta(
            geo, airfoil, delta, x_cg, clmax_table, params,
            alpha_range=alpha_range, spanwise_resolution=spanwise_resolution,
            stall_mass_kg=stall_mass_kg,
        )

    selectable = [
        d for d in delta_grid
        if delta_hard_min is None or d >= delta_hard_min - 1e-9
    ]
    feasible = [d for d in selectable if results[d]["feasible"]]
    if not feasible:
        return dict(
            ok=False,
            reason="no delta in the grid gives a feasible trimmed condition",
            CLmax=float("nan"),
            delta=float("nan"),
            stall=None,
            results=results,
        )

    best_delta = max(feasible, key=lambda d: results[d]["trim"]["CL"])
    best = results[best_delta]
    reason = (
        f"grid-limited (best at delta={delta_grid[0]:.0f} grid boundary)"
    )

    idx = delta_grid.index(best_delta)
    if delta_hard_min is not None and best_delta <= delta_hard_min + 1e-9:
        reason = f"delta-limit (hard {delta_hard_min:.0f} deg)"
    elif idx > 0:  # there is a more-negative delta in the grid
        d_bad = delta_grid[idx - 1]
        if delta_hard_min is not None and d_bad < delta_hard_min - 1e-9:
            reason = f"delta-limit (hard {delta_hard_min:.0f} deg)"
        elif not results[d_bad]["feasible"]:
            lo_d, hi_d = best_delta, d_bad  # lo feasible, hi infeasible
            while abs(lo_d - hi_d) > DELTA_REFINE_TOL_DEG:
                mid_d = 0.5 * (lo_d + hi_d)
                mid = evaluate_delta(
                    geo, airfoil, mid_d, x_cg, clmax_table, params,
                    alpha_range=alpha_range,
                    spanwise_resolution=spanwise_resolution,
                    stall_mass_kg=stall_mass_kg,
                )
                results[mid_d] = mid
                if mid["feasible"]:
                    lo_d = mid_d
                    best_delta = mid_d
                    best = mid
                else:
                    hi_d = mid_d
            bad_reason = results[hi_d]["stall_reason"]
            reason = (
                "stall-limited (max r(y) = 1 boundary)"
                if "stall" in bad_reason
                else f"trim-limited ({bad_reason})"
            )
        else:
            reason = ("trim-limited (interior maximum: trimmed CL falls at a "
                      "more negative delta)")

    return dict(
        ok=True,
        reason=reason,
        CLmax=best["trim"]["CL"],
        delta=best["delta_deg"],
        stall=best["stall"],
        results=results,
    )


# --------------------------------------------------------------------------- #
# Cruise
# --------------------------------------------------------------------------- #
def cd_breakdown(geo, ll, res, params):
    """Invisid vs profile drag split from the LiftingLine force build-up."""
    rho = float(params["env"]["rho_kgm3"])
    V = LLT_VELOCITY
    velocities = ll.get_velocity_at_points(
        points=ll.vortex_centers, vortex_strengths=ll.vortex_strengths
    )
    forces = (
        rho
        * np.cross(velocities, np.asarray(ll.vortex_bound_leg))
        * np.asarray(ll.vortex_strengths).reshape(-1, 1)
    )
    F_g = np.sum(forces, axis=0)
    F_w = ll.op_point.convert_axes(
        F_g[0], F_g[1], F_g[2], from_axes="geometry", to_axes="wind"
    )
    qS = 0.5 * rho * V * V * geo["S_m2"]
    cd_inv = -float(F_w[0]) / qS
    cd_total = sc(res["CD"])
    return cd_inv, cd_total - cd_inv


def bracket_cl_target(delta_results, CL_target):
    """Bracket CL_target on the RISING trim branch (least negative delta first).

    The trimmed CL is not monotonic in delta once the up-elevon lift loss or
    post-stall lift drop dominates: the same CL can be trimmed at a small and a
    large (near -25 deg) deflection. Sorting by CL and taking the first bracket
    can land on the wrong (high-drag, high-alpha) branch, so the search walks
    the samples in delta-descending order and returns the first rising crossing.
    """
    pairs = []
    for d, r in delta_results.items():
        tr = r["trim"]
        if tr["ok"] and finite(tr["CL"]):
            pairs.append((float(d), float(tr["CL"])))
    pairs.sort(key=lambda p: -p[0])  # delta descending (least negative first)
    for (d0, c0), (d1, c1) in zip(pairs[:-1], pairs[1:]):
        if d0 > d1 and c0 < CL_target <= c1:
            return (d0, c0), (d1, c1)
    return None


def find_cruise(geo, airfoil, x_cg, clmax_table, params, delta_results,
                alpha_range=ALPHA_RANGE,
                spanwise_resolution=LLT_SPANWISE_PER_SECTION,
                stall_mass_kg=None):
    """delta such that the trimmed CL equals the CL required at V_cruise."""
    rho = float(params["env"]["rho_kgm3"])
    g = float(params["env"]["g_ms2"])
    m_nom = float(params["phaseB"]["mass_nominal_kg"])
    V_cr = float(params["requirements"]["v_cruise_ms"])
    CL_target = 2.0 * m_nom * g / (rho * V_cr**2 * geo["S_m2"])

    br = bracket_cl_target(delta_results, CL_target)
    if br is None:
        return dict(
            ok=False,
            reason="required CL outside the trimmed delta range (rising branch)",
            CL_target=CL_target,
        )
    lo, hi = br  # lo: less negative delta, lower CL; hi: more negative, higher CL
    lo_d, hi_d = lo[0], hi[0]
    best_d, best_cl = min((lo, hi), key=lambda p: abs(p[1] - CL_target))
    best = delta_results[best_d]
    for _ in range(CRUISE_DELTA_ITERS):
        mid_d = 0.5 * (lo_d + hi_d)
        mid = evaluate_delta(geo, airfoil, mid_d, x_cg, clmax_table, params,
                             alpha_range=alpha_range,
                             spanwise_resolution=spanwise_resolution,
                             stall_mass_kg=stall_mass_kg)
        delta_results[mid_d] = mid
        if mid["trim"]["ok"] and finite(mid["trim"]["CL"]):
            cl_mid = mid["trim"]["CL"]
            if abs(cl_mid - CL_target) < abs(best["trim"]["CL"] - CL_target):
                best = mid
            if cl_mid < CL_target:
                lo_d = mid_d
            else:
                hi_d = mid_d
        else:
            hi_d = mid_d

    if not best["trim"]["ok"]:
        return dict(ok=False, reason="no converged trim during cruise solve",
                    CL_target=CL_target)
    tr = best["trim"]
    cd_inv, cd_profile = cd_breakdown(geo, tr["ll"], tr["res"], params)
    cd_total = tr["CD"]
    return dict(
        ok=True,
        reason="",
        CL_target=CL_target,
        CL_trim=tr["CL"],
        alpha_deg=tr["alpha_deg"],
        delta_deg=best["delta_deg"],
        CD=cd_total,
        CD_inv=cd_inv,
        CD_profile=cd_profile,
        LD=tr["CL"] / cd_total if cd_total > 0 else float("nan"),
        LD_extra=tr["CL"] / (cd_total + CD0_EXTRA),
    )


# --------------------------------------------------------------------------- #
# Iteration 2: CL-target solver, tip negative-stall check, battery pod
# --------------------------------------------------------------------------- #
def delta_for_cl(geo, airfoil, x_cg, CL_target, clmax_table, params,
                 delta_results, alpha_range=ALPHA_RANGE,
                 spanwise_resolution=LLT_SPANWISE_PER_SECTION,
                 stall_mass_kg=None, iters=5, tol=1.5e-3):
    """Elevon deflection whose trimmed CL equals CL_target (secant on CL(delta)).

    delta_results (from find_clmax) is reused as the starting bracket and is
    augmented with the new evaluations.
    """
    br = bracket_cl_target(delta_results, CL_target)
    if br is None:
        return dict(ok=False, delta_deg=float("nan"), alpha_deg=float("nan"),
                    CL=float("nan"),
                    reason="CL target not on the rising trim branch")
    lo, hi = br  # lo: less negative delta, lower CL

    best = None
    best_err = float("inf")
    for _ in range(iters):
        if abs(hi[1] - lo[1]) < 1e-9:
            break
        d_new = lo[0] + (CL_target - lo[1]) * (hi[0] - lo[0]) / (hi[1] - lo[1])
        d_new = min(max(d_new, min(hi[0], lo[0]) + 1e-3),
                    max(hi[0], lo[0]) - 1e-3)
        r = evaluate_delta(geo, airfoil, d_new, x_cg, clmax_table, params,
                           alpha_range=alpha_range,
                           spanwise_resolution=spanwise_resolution,
                           stall_mass_kg=stall_mass_kg)
        delta_results[d_new] = r
        tr = r["trim"]
        if not tr["ok"] or not finite(tr["CL"]) or tr["CL"] <= 0.0:
            break
        err = abs(tr["CL"] - CL_target)
        if err < best_err:
            best_err = err
            best = (d_new, tr)
        if err <= tol:
            break
        if tr["CL"] < CL_target:
            lo = (d_new, tr["CL"])
        else:
            hi = (d_new, tr["CL"])

    if best is None:
        return dict(ok=False, delta_deg=float("nan"), alpha_deg=float("nan"),
                    CL=float("nan"), reason="no converged trim during CL solve")
    d_best, tr_best = best
    rho = float(params["env"]["rho_kgm3"])
    g = float(params["env"]["g_ms2"])
    m_for_v = float(params["phaseB"]["mass_nominal_kg"]) \
        if stall_mass_kg is None else float(stall_mass_kg)
    if tr_best["CL"] > 0.0:
        V = math.sqrt(2.0 * m_for_v * g / (rho * geo["S_m2"] * tr_best["CL"]))
    else:
        V = float("nan")
    return dict(ok=True, delta_deg=float(d_best), alpha_deg=tr_best["alpha_deg"],
                CL=tr_best["CL"], V_ms=V, Cm=tr_best["Cm"],
                ll=tr_best["ll"], res=tr_best["res"],
                error=best_err, reason="")


def section_negative_stall(geo, ll, V, clmin_table, rho, mu):
    """Tip negative-stall check: ratio cl(y) / cl_min_2D(Re(y)).

    cl and cl_min are both negative, so the largest ratio is the most critical
    section (the section closest to negative stall).
    """
    if not finite(V) or V <= 0.0:
        return None
    y = np.asarray(ll.vortex_centers)[:, 1]
    mask = y > 1e-9
    gamma = np.asarray(ll.vortex_strengths).ravel()
    chords = np.asarray(ll.chords).ravel()
    cos_sweep = np.sum(
        np.asarray(ll.steady_freestream_direction) * -np.asarray(ll.local_forward_direction),
        axis=1,
    )
    cl = 2.0 * gamma / (V * chords * cos_sweep**2)
    Re = rho * V * chords / mu
    cl_min, below = clmin_2d(Re, clmin_table)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = cl / cl_min
    y_over_s = y[mask] / geo["semispan_m"]
    r_m = ratio[mask]
    idx = int(np.argmax(r_m))
    return dict(
        y_over_s=y_over_s,
        ratio=r_m,
        cl=cl[mask],
        Re=Re[mask],
        max_ratio=float(r_m[idx]),
        y_over_s_at_max=float(y_over_s[idx]),
        min_ratio=float(np.min(r_m)),
        Re_min=float(np.min(Re[mask])),
        Re_below_70k=bool(np.any(below[mask])),
    )


def battery_pod_metrics(geo, x_batt_m, branches):
    """Root-airfoil thickness over the 108 mm battery footprint and pod height."""
    half = 0.5 * BATTERY_LENGTH_M
    x0 = max(0.0, x_batt_m - half)
    x1 = min(geo["c_root_m"], x_batt_m + half)
    ahead_m = max(0.0, -(x_batt_m - half))
    if x1 <= x0:
        min_t = 0.0
    else:
        xs = np.linspace(x0, x1, 201)
        t = thickness_at_x(xs / geo["c_root_m"], branches) * geo["c_root_m"]
        min_t = float(np.min(t))
    pod_mm = POD_INNER_HEIGHT_MM + 2.0 * POD_SHELL_MM - 1000.0 * min_t
    return dict(
        ahead_of_le_mm=1000.0 * ahead_m,
        min_thickness_mm=1000.0 * min_t,
        pod_height_needed_mm=pod_mm,
        footprint_clipped=bool(x_batt_m - half < 0.0
                               or x_batt_m + half > geo["c_root_m"]),
    )


# --------------------------------------------------------------------------- #
# CG budget
# --------------------------------------------------------------------------- #
def cg_budget(geo, params, x_cg_targets):
    """Solve battery CG positions for the requested total-CG targets."""
    comps = params["components"]
    allow = comps["allowances"]
    layout = params["phaseB"]["layout_x_mm"]
    g = float(params["env"]["g_ms2"])

    c_root = geo["c_root_m"]
    c_tip = geo["c_tip_m"]
    semis = geo["semispan_m"]
    tan_sweep = geo["tan_sweep"]

    # Airframe: skin + ribs at the planform area centroid, spar at the spar line.
    masses = pa.airframe_mass(params, geo["S_m2"], geo["span_m"])
    m_skin_ribs = masses["skin_mass_kg"] + masses["ribs_mass_kg"]
    m_spar = masses["spar_mass_kg"]

    y = np.linspace(0.0, semis, 2001)
    c = c_root + (c_tip - c_root) * (y / semis)
    xle = tan_sweep * y
    area_half = _trapz(c, y)
    x_centroid = _trapz(xle * c + 0.5 * c**2, y) / area_half
    x_spar = _trapz(xle + SPAR_X_FRACTION * c, y) / semis

    def mm(value):
        return 0.001 * float(value)

    servo_y = SERVO_Y_FRACTION * semis
    servo_f = servo_y / semis
    servo_x = x_le_at(geo, servo_f) + 0.60 * chord_at(geo, servo_f)

    items = [
        # name, mass [kg], x [m], note
        ("skin_ribs", m_skin_ribs, x_centroid, "area centroid"),
        ("spar", m_spar, x_spar, "spar line x_LE+0.30c, span-averaged"),
        ("camera", comps["fpv_camera"]["mass_g"] / 1000.0,
         float(layout["camera"]) * 0.001, "params layout"),
        ("nose_pod", float(params["phaseB"]["nose_pod_mass_g"]) / 1000.0,
         float(layout["nose_pod_shell"]) * 0.001, "params layout"),
        ("fc", comps["fc"]["mass_g"] / 1000.0, 0.35 * c_root, "0.35*c_root"),
        ("gps", comps["gps"]["mass_g"] / 1000.0, 0.35 * c_root, "0.35*c_root"),
        ("wiring_allowance", float(allow["wiring_connectors_g"]) / 1000.0,
         0.50 * c_root, "0.50*c_root"),
        ("esc", comps["esc"]["mass_g"] / 1000.0, c_root - mm(60), "c_root-60mm"),
        ("motor", comps["motor"]["mass_g"] / 1000.0, c_root + mm(25), "c_root+25mm"),
        ("prop_allowance", float(allow["prop_and_adapter_g"]) / 1000.0,
         c_root + mm(45), "c_root+45mm"),
        ("servos", comps["servo"]["mass_g"] * float(comps["servo"]["qty"]) / 1000.0,
         servo_x, "y=0.35*semispan, x_LE+0.60c"),
        ("linkage_allowance", float(allow["linkage_horns_g"]) / 1000.0,
         servo_x, "ASSUMPTION: at servo station"),
        ("vtx_allowance", float(allow["vtx_and_antenna_g"]) / 1000.0,
         float(layout["camera"]) * 0.001, "ASSUMPTION: at camera station"),
        ("adhesive_allowance", float(allow["adhesive_hardware_g"]) / 1000.0,
         x_centroid, "ASSUMPTION: at airframe centroid"),
    ]
    m_batt = comps["battery"]["mass_g"] / 1000.0

    m_other = sum(m for _, m, _, _ in items)
    moment_other = sum(m * x for _, m, x, _ in items)
    m_total = m_other + m_batt

    x_batt = {}
    for sm_pct, x_cg in x_cg_targets.items():
        xb = (m_total * x_cg - moment_other) / m_batt
        x_batt[sm_pct] = xb

    return dict(
        skin_mass_kg=masses["skin_mass_kg"],
        ribs_mass_kg=masses["ribs_mass_kg"],
        spar_mass_kg=masses["spar_mass_kg"],
        airframe_mass_kg=masses["airframe_mass_kg"],
        x_centroid_m=x_centroid,
        x_spar_m=x_spar,
        items=items,
        battery_mass_kg=m_batt,
        mass_other_kg=m_other,
        mass_total_kg=m_total,
        x_batt_m=x_batt,
    )


# --------------------------------------------------------------------------- #
# One grid point
# --------------------------------------------------------------------------- #
def run_point(cand_key, cand, sweep_le_deg, washout_deg, params):
    airfoil = load_airfoil()
    clmax_table = load_clmax_table()
    rho = float(params["env"]["rho_kgm3"])
    mu = float(params["env"]["mu_Pas"])
    g = float(params["env"]["g_ms2"])
    m_nom = float(params["phaseB"]["mass_nominal_kg"])
    m_mtow = float(params["phaseB"]["mass_mtow_kg"])
    sm_target = float(params["phaseB"]["static_margin_target_pct"]) / 100.0

    geo = geometry(cand_key, cand, sweep_le_deg, washout_deg)
    mac = geo["mac_m"]

    # ---- 2. VLM wing-alone stability
    vlm = run_vlm(geo, airfoil)
    x_np_vlm = vlm["x_np_m"]

    # ---- 3. CG targets
    x_cg = x_np_vlm - sm_target * mac
    x_cg_targets = {
        6.0: x_np_vlm - 0.06 * mac,
        8.0: x_cg,
        10.0: x_np_vlm - 0.10 * mac,
    }

    # ---- 4a. LiftingLine neutral point cross-check and trim at delta = 0
    llt_np = llt_neutral_point(geo, airfoil)
    x_np_llt = llt_np["x_np_m"]
    tr0 = trim(geo, airfoil, 0.0, x_cg)
    if tr0["ok"] and finite(tr0["CL"]) and tr0["CL"] > 0.0:
        V_trim0 = math.sqrt(2.0 * m_nom * g / (rho * geo["S_m2"] * tr0["CL"]))
    else:
        V_trim0 = float("nan")

    # ---- 4b. trimmed CL_max sweep
    clmax_info = find_clmax(geo, airfoil, x_cg, clmax_table, params)
    if clmax_info["ok"]:
        CLmax = clmax_info["CLmax"]
        V_stall = math.sqrt(2.0 * m_mtow * g / (rho * geo["S_m2"] * CLmax)) \
            if CLmax > 0 else float("nan")
        st = clmax_info["stall"]
        stall_y = st["y_over_s_at_max"]
        stall_r = st["max_r"]
        stall_Re_min = st["Re_min"]
        stall_Re_below = st["Re_below_70k"]
        spanwise = {
            "y_over_s": st["y_over_s"].tolist(),
            "r": st["r"].tolist(),
            "delta_deg": clmax_info["delta"],
            "CL": CLmax,
        }
    else:
        CLmax = float("nan")
        V_stall = float("nan")
        stall_y = float("nan")
        stall_r = float("nan")
        stall_Re_min = float("nan")
        stall_Re_below = False
        spanwise = None

    # ---- 5. cruise
    delta_results = clmax_info["results"]
    cruise_info = find_cruise(geo, airfoil, x_cg, clmax_table, params, delta_results)

    # ---- 6. CG budget
    cg = cg_budget(geo, params, x_cg_targets)
    x_batt_6 = cg["x_batt_m"][6.0]
    x_batt_8 = cg["x_batt_m"][8.0]
    x_batt_10 = cg["x_batt_m"][10.0]
    batt_front_8 = x_batt_8 - 0.5 * BATTERY_LENGTH_M

    flags = []
    if not tr0["ok"]:
        flags.append(f"trim0_fail({tr0['reason']})")
    if not clmax_info["ok"]:
        flags.append("clmax_fail")
    elif "stall-limited" not in clmax_info["reason"] and "trim-limited" not in clmax_info["reason"]:
        flags.append("clmax_grid_limited")
    if not cruise_info["ok"]:
        flags.append(f"cruise_fail({cruise_info['reason']})")
    if stall_Re_below:
        flags.append("Re<70k")
    if not (batt_front_8 >= LONG_NOSE_LIMIT_M):
        flags.append("long_nose_needed")

    row = dict(
        candidate=cand_key,
        span_m=geo["span_m"],
        S_m2=geo["S_m2"],
        taper=geo["taper"],
        sweep_le_deg=geo["sweep_le_deg"],
        washout_deg=geo["washout_deg"],
        c_root_mm=1000.0 * geo["c_root_m"],
        c_tip_mm=1000.0 * geo["c_tip_m"],
        AR=geo["aspect_ratio"],
        MAC_mm=1000.0 * mac,
        y_MAC_mm=1000.0 * geo["y_mac_m"],
        x_LE_MAC_mm=1000.0 * geo["x_le_mac_m"],
        CL_alpha_per_rad=vlm["CL_alpha_per_rad"],
        dCm_dCL_vlm=vlm["dCm_dCL"],
        x_np_vlm_mm=1000.0 * x_np_vlm,
        Cm_about_np_vlm=vlm["Cm_about_np"],
        x_cg_sm6_mm=1000.0 * x_cg_targets[6.0],
        x_cg_sm8_mm=1000.0 * x_cg_targets[8.0],
        x_cg_sm10_mm=1000.0 * x_cg_targets[10.0],
        dCm_dCL_llt=llt_np["dCm_dCL"],
        x_np_llt_mm=1000.0 * x_np_llt,
        Cm_about_np_llt=llt_np["Cm_about_np"],
        dx_np_llt_minus_vlm_mm=1000.0 * (x_np_llt - x_np_vlm),
        trim0_ok=bool(tr0["ok"]),
        trim0_alpha_deg=tr0["alpha_deg"],
        trim0_Cm=tr0["Cm"],
        CL_trim0=tr0["CL"],
        V_trim0_ms=V_trim0,
        CLmax_trim=CLmax,
        delta_at_CLmax_deg=clmax_info["delta"] if clmax_info["ok"] else float("nan"),
        stall_onset_y_over_s=stall_y,
        stall_max_r=stall_r,
        stall_Re_min=stall_Re_min,
        stall_Re_below_70k=bool(stall_Re_below),
        V_stall_ms=V_stall,
        clmax_limit_reason=clmax_info["reason"] if clmax_info["ok"] else clmax_info["reason"],
        cruise_ok=bool(cruise_info["ok"]),
        CL_cruise_target=cruise_info["CL_target"],
        CL_cruise_trim=cruise_info.get("CL_trim", float("nan")),
        delta_cruise_deg=cruise_info.get("delta_deg", float("nan")),
        cruise_alpha_deg=cruise_info.get("alpha_deg", float("nan")),
        CD_cruise=cruise_info.get("CD", float("nan")),
        CDi_cruise=cruise_info.get("CD_inv", float("nan")),
        CD_profile_cruise=cruise_info.get("CD_profile", float("nan")),
        LD_cruise=cruise_info.get("LD", float("nan")),
        LD_cruise_extra_cd0=cruise_info.get("LD_extra", float("nan")),
        airframe_mass_g=1000.0 * cg["airframe_mass_kg"],
        skin_mass_g=1000.0 * cg["skin_mass_kg"],
        ribs_mass_g=1000.0 * cg["ribs_mass_kg"],
        spar_mass_g=1000.0 * cg["spar_mass_kg"],
        x_airframe_centroid_mm=1000.0 * cg["x_centroid_m"],
        x_spar_line_mm=1000.0 * cg["x_spar_m"],
        mass_components_no_battery_g=1000.0 * cg["mass_other_kg"],
        mass_total_budget_g=1000.0 * cg["mass_total_kg"],
        x_batt_sm6_mm=1000.0 * x_batt_6,
        x_batt_sm8_mm=1000.0 * x_batt_8,
        x_batt_sm10_mm=1000.0 * x_batt_10,
        battery_front_sm8_mm=1000.0 * batt_front_8,
        long_nose_needed=bool(batt_front_8 < LONG_NOSE_LIMIT_M),
        flags=";".join(flags),
    )

    extra = dict(
        delta_results=[
            dict(
                delta_deg=d,
                trim_ok=bool(r["trim"]["ok"]),
                alpha_deg=r["trim"]["alpha_deg"],
                CL=r["trim"]["CL"],
                V_trim=r["V_trim"],
                max_r=(r["stall"]["max_r"] if r["stall"] else float("nan")),
                stall_y_over_s=(r["stall"]["y_over_s_at_max"] if r["stall"] else float("nan")),
                feasible=bool(r["feasible"]),
                stall_reason=r["stall_reason"],
            )
            for d, r in sorted(delta_results.items())
        ],
        spanwise=spanwise,
        clmax_ok=bool(clmax_info["ok"]),
        clmax_delta=clmax_info["delta"] if clmax_info["ok"] else float("nan"),
        clmax_reason=clmax_info["reason"],
    )
    return row, extra


# --------------------------------------------------------------------------- #
# Iteration 2 grid point (relaxed brackets, hard -20 deg elevon limit)
# --------------------------------------------------------------------------- #
def run_point_it2(cand_key, cand, sweep_le_deg, washout_deg, sm_pct, params,
                  spanwise_resolution=IT2_SPANWISE_PER_SECTION):
    airfoil = load_airfoil()
    clmax_table = load_clmax_table()
    clmin_table = load_clmin_table()
    branches = airfoil_thickness_norm(airfoil.coordinates)
    rho = float(params["env"]["rho_kgm3"])
    mu = float(params["env"]["mu_Pas"])
    g = float(params["env"]["g_ms2"])
    m_nom = float(params["phaseB"]["mass_nominal_kg"])
    m_mtow = float(params["phaseB"]["mass_mtow_kg"])
    sm = float(sm_pct) / 100.0

    geo = geometry(cand_key, cand, sweep_le_deg, washout_deg)
    mac = geo["mac_m"]

    # ---- VLM stability and CG for this static margin
    vlm = run_vlm(geo, airfoil)
    x_np_vlm = vlm["x_np_m"]
    x_cg = x_np_vlm - sm * mac
    x_cg_targets = {
        5.0: x_np_vlm - 0.05 * mac,
        6.0: x_np_vlm - 0.06 * mac,
        8.0: x_np_vlm - 0.08 * mac,
    }

    # ---- LLT NP cross-check at the iteration-2 mesh
    llt_np = llt_neutral_point(geo, airfoil,
                               spanwise_resolution=spanwise_resolution)
    x_np_llt = llt_np["x_np_m"]

    # ---- trim at delta = 0 (continuity with iteration 1)
    tr0 = trim(geo, airfoil, 0.0, x_cg, alpha_range=IT2_ALPHA_RANGE,
               spanwise_resolution=spanwise_resolution)
    if tr0["ok"] and finite(tr0["CL"]) and tr0["CL"] > 0.0:
        V_trim0 = math.sqrt(2.0 * m_nom * g / (rho * geo["S_m2"] * tr0["CL"]))
    else:
        V_trim0 = float("nan")

    # ---- trimmed CLmax with the hard -20 deg elevon limit; Re at MTOW speed
    clmax_info = find_clmax(
        geo, airfoil, x_cg, clmax_table, params,
        delta_grid=IT2_DELTA_GRID,
        delta_hard_min=IT2_DELTA_HARD_MIN,
        alpha_range=IT2_ALPHA_RANGE,
        spanwise_resolution=spanwise_resolution,
        stall_mass_kg=m_mtow,
    )
    delta_results = clmax_info["results"]
    if clmax_info["ok"]:
        CLmax = clmax_info["CLmax"]
        V_stall = math.sqrt(2.0 * m_mtow * g / (rho * geo["S_m2"] * CLmax)) \
            if CLmax > 0 else float("nan")
        st = clmax_info["stall"]
        stall_y = st["y_over_s_at_max"]
        stall_r = st["max_r"]
        stall_Re_min = st["Re_min"]
        stall_Re_below = st["Re_below_70k"]
        spanwise = {
            "y_over_s": st["y_over_s"].tolist(),
            "r": st["r"].tolist(),
            "delta_deg": clmax_info["delta"],
            "CL": CLmax,
        }
    else:
        CLmax = float("nan")
        V_stall = float("nan")
        stall_y = float("nan")
        stall_r = float("nan")
        stall_Re_min = float("nan")
        stall_Re_below = False
        spanwise = None

    # ---- information only: CLmax candidate at delta = -25 deg
    info25 = delta_results.get(IT2_DELTA_INFO_ONLY)
    if info25 is not None and info25["trim"]["ok"] and info25["stall"] is not None:
        CL_at_25 = info25["trim"]["CL"]
        r_at_25 = info25["stall"]["max_r"]
        delta25_feasible = bool(info25["feasible"])
        y_at_25 = info25["stall"]["y_over_s_at_max"]
    else:
        CL_at_25 = float("nan")
        r_at_25 = float("nan")
        delta25_feasible = False
        y_at_25 = float("nan")

    # ---- cruise at V_cruise, m_nominal
    cruise_info = find_cruise(
        geo, airfoil, x_cg, clmax_table, params, delta_results,
        alpha_range=IT2_ALPHA_RANGE,
        spanwise_resolution=spanwise_resolution,
        stall_mass_kg=None,
    )

    # ---- elevon deflection at CL = 0.20, 0.31, 0.50 (nominal mass)
    d020 = delta_for_cl(geo, airfoil, x_cg, IT2_TARGET_CLS[0], clmax_table,
                        params, delta_results,
                        alpha_range=IT2_ALPHA_RANGE,
                        spanwise_resolution=spanwise_resolution,
                        stall_mass_kg=None)
    # CL 0.31 is the cruise target (2 m g / (rho V^2 S) = 0.3098); reuse it.
    d031 = dict(ok=bool(cruise_info["ok"]),
                delta_deg=cruise_info.get("delta_deg", float("nan")),
                alpha_deg=cruise_info.get("alpha_deg", float("nan")),
                CL=cruise_info.get("CL_trim", float("nan")))
    d050 = delta_for_cl(geo, airfoil, x_cg, IT2_TARGET_CLS[2], clmax_table,
                        params, delta_results,
                        alpha_range=IT2_ALPHA_RANGE,
                        spanwise_resolution=spanwise_resolution,
                        stall_mass_kg=None)
    margin_deg = (d050["delta_deg"] - IT2_DELTA_HARD_MIN) if d050["ok"] \
        else float("nan")

    # ---- tip negative-stall check at CL = 0.15 (Re at MTOW speed)
    neg_trim = delta_for_cl(geo, airfoil, x_cg, IT2_NEG_CHECK_CL, clmax_table,
                            params, delta_results,
                            alpha_range=IT2_ALPHA_RANGE,
                            spanwise_resolution=spanwise_resolution,
                            stall_mass_kg=m_mtow)
    if neg_trim["ok"]:
        ns = section_negative_stall(geo, neg_trim["ll"], neg_trim["V_ms"],
                                    clmin_table, rho, mu)
    else:
        ns = None
    if ns is not None:
        neg_ratio = ns["max_ratio"]
        neg_y = ns["y_over_s_at_max"]
        neg_Re_min = ns["Re_min"]
        neg_below = ns["Re_below_70k"]
        neg_span = {
            "y_over_s": ns["y_over_s"].tolist(),
            "ratio": ns["ratio"].tolist(),
            "cl": ns["cl"].tolist(),
        }
    else:
        neg_ratio = float("nan")
        neg_y = float("nan")
        neg_Re_min = float("nan")
        neg_below = False
        neg_span = None

    # ---- CG budget and battery pod
    cg = cg_budget(geo, params, x_cg_targets)
    x_batt = cg["x_batt_m"][float(sm_pct)]
    batt_front = x_batt - 0.5 * BATTERY_LENGTH_M
    pod = battery_pod_metrics(geo, x_batt, branches)

    # ---- feasibility flags
    f1 = bool(finite(V_stall) and V_stall <= IT2_VSTALL_REQ_MS)
    f1_relaxed = bool(finite(V_stall) and V_stall <= IT2_VSTALL_RELAXED_MS)
    f2 = bool(finite(cruise_info.get("delta_deg", float("nan")))
              and abs(cruise_info["delta_deg"]) <= IT2_CRUISE_DELTA_MAX_DEG)
    f3 = bool(finite(margin_deg) and margin_deg >= IT2_AUTHORITY_MIN_DEG)
    f4 = bool(finite(neg_ratio) and neg_ratio <= IT2_NEG_CHECK_RATIO)
    f5 = bool(finite(stall_y) and stall_y <= IT2_STALL_ONSET_MAX_Y_OVER_S)
    all_pass = bool(f1 and f2 and f3 and f4 and f5)

    flag_tags = []
    for name, ok in (("F1", f1), ("F2", f2), ("F3", f3), ("F4", f4), ("F5", f5)):
        flag_tags.append(f"{name}_{'pass' if ok else 'fail'}")
    if f1_relaxed and not f1:
        flag_tags.append("F1_relaxed_only")
    if not clmax_info["ok"]:
        flag_tags.append("clmax_fail")
    if not cruise_info["ok"]:
        flag_tags.append(f"cruise_fail({cruise_info['reason']})")
    if d050["ok"] is False:
        flag_tags.append("no_delta_at_CL050")
    if stall_Re_below:
        flag_tags.append("Re<70k")

    row = dict(
        candidate=cand_key,
        span_m=geo["span_m"],
        S_m2=geo["S_m2"],
        taper=geo["taper"],
        sweep_le_deg=geo["sweep_le_deg"],
        washout_deg=geo["washout_deg"],
        SM_pct=float(sm_pct),
        c_root_mm=1000.0 * geo["c_root_m"],
        c_tip_mm=1000.0 * geo["c_tip_m"],
        AR=geo["aspect_ratio"],
        MAC_mm=1000.0 * mac,
        y_MAC_mm=1000.0 * geo["y_mac_m"],
        x_LE_MAC_mm=1000.0 * geo["x_le_mac_m"],
        CL_alpha_per_rad=vlm["CL_alpha_per_rad"],
        dCm_dCL_vlm=vlm["dCm_dCL"],
        x_np_vlm_mm=1000.0 * x_np_vlm,
        Cm_about_np_vlm=vlm["Cm_about_np"],
        x_cg_mm=1000.0 * x_cg,
        x_np_llt_mm=1000.0 * x_np_llt,
        dx_np_llt_minus_vlm_mm=1000.0 * (x_np_llt - x_np_vlm),
        trim0_ok=bool(tr0["ok"]),
        trim0_alpha_deg=tr0["alpha_deg"],
        CL_trim0=tr0["CL"],
        V_trim0_ms=V_trim0,
        CLmax_trim=CLmax,
        delta_at_CLmax_deg=clmax_info["delta"] if clmax_info["ok"] else float("nan"),
        clmax_limit_reason=clmax_info["reason"],
        stall_onset_y_over_s=stall_y,
        stall_max_r=stall_r,
        stall_Re_min=stall_Re_min,
        stall_Re_below_70k=bool(stall_Re_below),
        V_stall_ms=V_stall,
        CL_trim_at_delta25=CL_at_25,
        stall_max_r_at_delta25=r_at_25,
        stall_onset_y_over_s_at_delta25=y_at_25,
        delta25_feasible=bool(delta25_feasible),
        cruise_ok=bool(cruise_info["ok"]),
        CL_cruise_target=cruise_info["CL_target"],
        CL_cruise_trim=cruise_info.get("CL_trim", float("nan")),
        delta_cruise_deg=cruise_info.get("delta_deg", float("nan")),
        cruise_alpha_deg=cruise_info.get("alpha_deg", float("nan")),
        CD_cruise=cruise_info.get("CD", float("nan")),
        CDi_cruise=cruise_info.get("CD_inv", float("nan")),
        CD_profile_cruise=cruise_info.get("CD_profile", float("nan")),
        LD_cruise=cruise_info.get("LD", float("nan")),
        LD_cruise_extra_cd0=cruise_info.get("LD_extra", float("nan")),
        delta_trim_CL020_deg=d020["delta_deg"],
        delta_trim_CL031_deg=d031["delta_deg"],
        delta_trim_CL050_deg=d050["delta_deg"],
        pitch_authority_margin_deg=margin_deg,
        neg_stall_CL=IT2_NEG_CHECK_CL,
        neg_stall_ratio=neg_ratio,
        neg_stall_y_over_s=neg_y,
        neg_stall_Re_min=neg_Re_min,
        neg_stall_Re_below_70k=bool(neg_below),
        airframe_mass_g=1000.0 * cg["airframe_mass_kg"],
        mass_total_budget_g=1000.0 * cg["mass_total_kg"],
        x_airframe_centroid_mm=1000.0 * cg["x_centroid_m"],
        x_spar_line_mm=1000.0 * cg["x_spar_m"],
        x_batt_mm=1000.0 * x_batt,
        battery_front_mm=1000.0 * batt_front,
        battery_ahead_of_le_mm=pod["ahead_of_le_mm"],
        footprint_min_thickness_mm=pod["min_thickness_mm"],
        pod_height_needed_mm=pod["pod_height_needed_mm"],
        footprint_clipped=bool(pod["footprint_clipped"]),
        f1_vstall_ok=f1,
        f1_relaxed_vstall_ok=f1_relaxed,
        f2_cruise_delta_ok=f2,
        f3_authority_ok=f3,
        f4_neg_stall_ok=f4,
        f5_stall_onset_ok=f5,
        all_flags_pass=all_pass,
        flags=";".join(flag_tags),
    )

    extra = dict(
        delta_results=[
            dict(
                delta_deg=d,
                trim_ok=bool(r["trim"]["ok"]),
                alpha_deg=r["trim"]["alpha_deg"],
                CL=r["trim"]["CL"],
                V_trim=r["V_trim"],
                max_r=(r["stall"]["max_r"] if r["stall"] else float("nan")),
                stall_y_over_s=(r["stall"]["y_over_s_at_max"] if r["stall"] else float("nan")),
                feasible=bool(r["feasible"]),
                stall_reason=r["stall_reason"],
            )
            for d, r in sorted(delta_results.items())
        ],
        spanwise=spanwise,
        neg_spanwise=neg_span,
        clmax_ok=bool(clmax_info["ok"]),
        clmax_delta=clmax_info["delta"] if clmax_info["ok"] else float("nan"),
        clmax_reason=clmax_info["reason"],
    )
    return row, extra


# --------------------------------------------------------------------------- #
# CSV / Markdown / plot
# --------------------------------------------------------------------------- #
def write_csv(rows, path):
    rows = [{k: plain(v) for k, v in r.items()} for r in rows]
    fieldnames = []
    for r in rows:
        for k in r:
            if k not in fieldnames:
                fieldnames.append(k)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow({
                k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()
            })


def write_markdown(rows, path, params, n_workers, runtime_s):
    b = params["phaseB"]
    lines = []
    lines.append("# FW-1 Phase B -- longitudinal stability, trim, stall and CG budget\n")
    lines.append(
        f"Grid: {len(b['candidates'])} candidates x {len(b['sweep_le_deg_grid'])} LE sweeps "
        f"x {len(b['washout_deg_grid'])} washouts = {len(rows)} points. "
        f"Mass: nominal {b['mass_nominal_kg']:.2f} kg, MTOW {b['mass_mtow_kg']:.2f} kg. "
        f"Static-margin target {b['static_margin_target_pct']:.1f} % MAC. "
        f"Runtime {runtime_s:.0f} s on {n_workers} workers.\n"
    )
    lines.append("## Methods and settings\n")
    lines.append(
        "- **VLM** (wing alone, no elevon): s5010 cambered thin surface, "
        f"{VLM_SPANWISE} spanwise x {VLM_CHORDWISE} chordwise panels per half, wake aligned "
        f"with the freestream (validated in `analysis/vlm_validation.py`), alpha = "
        f"{list(VLM_ALPHAS)} deg, V = {VLM_VELOCITY:.1f} m/s, xyz_ref = root LE, "
        "c_ref = MAC. `x_np = x_ref - dCm/dCL * MAC`; `Cm` about the NP is the constant "
        "term of `Cm - (dCm/dCL) CL`.\n"
        f"- **LiftingLine**: NeuralFoil section model `model_size=\"{LLT_MODEL_SIZE}\"`, "
        f"spanwise_resolution {LLT_SPANWISE_PER_SECTION} per section, sections at "
        f"y/semispan = {list(LLT_XSEC_FRACS)}, wake aligned with the freestream. "
        "Elevon = `ControlSurface(symmetric=True, hinge_point=0.75)` on the sections at "
        "0.25/0.45/0.65 semispan, i.e. covering y/s = 0.25..0.95 (params.phaseB.elevon). "
        "**Sign**: AeroSandbox deflection is downwards-positive, so negative delta is "
        "trailing-edge-up and produces the nose-up moment used for trim.\n"
        "- **Trim**: bisection on alpha in "
        f"[{ALPHA_RANGE[0]:.0f}, {ALPHA_RANGE[1]:.0f}] deg for Cm = 0 about x_cg "
        f"({TRIM_ITERS} bisection steps, ~0.06 deg resolution). `V_trim = "
        "sqrt(2 m_nominal g / (rho S CL_trim))`.\n"
        "- **Stall ratio**: per-section lift coefficient from the LLT solution "
        "`cl = 2 Gamma / (V c cos^2 theta)` (reproduces the LLT's internal NeuralFoil "
        "section CL to ~0.006 mean). `cl_max_2D(Re)` from the s5010 XFOIL polars at "
        "Re = 70k/120k/200k/300k, interpolated linearly in log(Re), clamped to the table "
        "ends; Re below 70k is flagged. Re uses the local chord and `V_trim` at "
        "m_nominal. `CLmax_trim` is the highest trimmed CL with `max r(y) <= 1`, with "
        f"delta refined by bisection to {DELTA_REFINE_TOL_DEG} deg. `V_stall = "
        "sqrt(2 m_mtow g / (rho S CLmax_trim))`.\n"
        "- **Cruise**: delta solved (bisection) so that the trimmed CL equals the CL "
        f"required at {params['requirements']['v_cruise_ms']:.1f} m/s and m_nominal. "
        f"`CD` is the LiftingLine total (inviscid + NeuralFoil profile). An extra "
        f"`CD0_extra = {CD0_EXTRA:.3f}` is added for pod, fins and surface roughness "
        "(ASSUMPTION) in the `L/D ... extra CD0` column and in the CSV.\n"
        "- **CG budget**: skin + ribs at the planform area centroid, spar at the "
        f"span-averaged line `x_LE + {SPAR_X_FRACTION:.2f} c`, components at "
        "`params.phaseB.layout_x_mm`, nose pod 40 g at its layout station. Allowance "
        "placements not in params (ASSUMPTIONS): linkage at the servo station, "
        "VTX/antenna at the camera station, adhesive/hardware at the airframe centroid. "
        "Battery (172 g, 108 mm long) CG solved so the total CG equals x_cg at SM 8 %, "
        "and the SM 6..10 % range is reported.\n"
    )

    lines.append("## Results\n")
    header = (
        "| cand | sweep [deg] | washout [deg] | MAC [mm] | x_np [mm] | x_cg(8%) [mm] | "
        "dNP LLT-VLM [mm] | CL_trim0 | V_trim0 [m/s] | CLmax_trim | delta@CLmax [deg] | "
        "stall y/s | V_stall [m/s] | delta_cruise [deg] | L/D cruise (extra CD0) | "
        "x_batt [mm] | x_batt range (SM6..10) [mm] | flags |"
    )
    lines.append(header)
    lines.append("|" + "---|" * (header.count("|") - 1))
    for r in rows:
        xb_range = f"{fmt(r['x_batt_sm10_mm'], 1)} .. {fmt(r['x_batt_sm6_mm'], 1)}"
        lines.append(
            "| {cand} | {sweep:.0f} | {wash:.0f} | {mac} | {xnp} | {xcg} | {dnp} | "
            "{cl0} | {vt0} | {clmax} | {dclmax} | {stall_y} | {vstall} | {dcr} | "
            "{ld} | {xb} | {xbr} | {flags} |".format(
                cand=r["candidate"],
                sweep=r["sweep_le_deg"],
                wash=r["washout_deg"],
                mac=fmt(r["MAC_mm"], 1),
                xnp=fmt(r["x_np_vlm_mm"], 1),
                xcg=fmt(r["x_cg_sm8_mm"], 1),
                dnp=fmt(r["dx_np_llt_minus_vlm_mm"], 1),
                cl0=fmt(r["CL_trim0"], 3),
                vt0=fmt(r["V_trim0_ms"], 1),
                clmax=fmt(r["CLmax_trim"], 3),
                dclmax=fmt(r["delta_at_CLmax_deg"], 1),
                stall_y=fmt(r["stall_onset_y_over_s"], 2),
                vstall=fmt(r["V_stall_ms"], 1),
                dcr=fmt(r["delta_cruise_deg"], 1),
                ld=fmt(r["LD_cruise_extra_cd0"], 2),
                xb=fmt(r["x_batt_sm8_mm"], 1),
                xbr=xb_range,
                flags=r["flags"] if r["flags"] else "-",
            )
        )
    lines.append("")

    # Aggregate diagnostics
    n_trim0_fail = sum(1 for r in rows if not r["trim0_ok"])
    n_clmax_fail = sum(1 for r in rows if not math.isfinite(r["CLmax_trim"]))
    n_cruise_fail = sum(1 for r in rows if not r["cruise_ok"])
    n_stall_limited = sum(
        1 for r in rows if "stall-limited" in str(r["clmax_limit_reason"])
    )
    n_trim_limited = sum(
        1 for r in rows if "trim-limited" in str(r["clmax_limit_reason"])
    )
    n_grid_limited = sum(
        1 for r in rows
        if "grid-limited" in str(r["clmax_limit_reason"])
    )
    n_re_flag = sum(1 for r in rows if r["stall_Re_below_70k"])
    vstall_vals = [r["V_stall_ms"] for r in rows if math.isfinite(r["V_stall_ms"])]
    ld_vals = [r["LD_cruise_extra_cd0"] for r in rows if math.isfinite(r["LD_cruise_extra_cd0"])]
    lines.append("## Aggregate diagnostics\n")
    lines.append(f"- Points: {len(rows)}; trim0 failures: {n_trim0_fail}; "
                 f"CLmax failures: {n_clmax_fail}; cruise failures: {n_cruise_fail}.")
    lines.append(f"- CLmax limitation: stall-limited {n_stall_limited}, "
                 f"trim/alpha-bracket-limited {n_trim_limited}, "
                 f"grid-limited {n_grid_limited}.")
    lines.append(f"- Points with any section Re < 70k in the stall check: {n_re_flag}.")
    if vstall_vals:
        lines.append(f"- V_stall at MTOW: min {min(vstall_vals):.2f} m/s, "
                     f"median {np.median(vstall_vals):.2f} m/s, "
                     f"max {max(vstall_vals):.2f} m/s "
                     f"(requirement {params['requirements']['v_stall_max_ms']:.1f} m/s).")
    if ld_vals:
        lines.append(f"- Cruise L/D incl. extra CD0 = {CD0_EXTRA:.3f}: "
                     f"min {min(ld_vals):.2f}, median {np.median(ld_vals):.2f}, "
                     f"max {max(ld_vals):.2f}.")
    lines.append("")

    lines.append("## Limitations\n")
    lines.append(
        "1. **LLT vs VLM neutral point.** The LiftingLine NP sits aft of the VLM NP, "
        "and the difference grows with LE sweep (the LLT puts more load outboard on "
        "a swept wing, which moves the aerodynamic centre aft). The VLM is the "
        "validated solver (mesh-insensitive, matches Helmbold CL_alpha and the "
        "quarter-MAC estimate in `analysis/vlm_validation.py`), so x_cg is set from "
        "the VLM NP; the LLT NP is reported as a cross-check. If the LLT NP is more "
        "realistic the effective static margin is larger than the 8 % target.\n"
        "2. **LLT mesh sensitivity.** The LiftingLine is not fully converged at "
        f"{LLT_SPANWISE_PER_SECTION} panels/section (25 per half): NP, trim CL and "
        "elevon authority all shift by a few percent with refinement; the "
        "`--sanity` output records a mesh study.\n"
        "3. **VLM camber-line CL0** is much lower than the 2D viscous airfoil CL0, so "
        "the VLM is used only for the neutral point and lift slope, never for trim or "
        "stall; trim/stall come from the NeuralFoil-based LiftingLine.\n"
        "4. **Twist axis.** AeroSandbox twists each section about its leading edge "
        "(the twist axis is the quarter-chord line projected on Y-Z). The requested "
        "quarter-chord twist would move the tip leading edge by about (c/4) sin(washout) "
        "~ 3 mm, equivalent to ~0.3 deg of dihedral; this is not modelled.\n"
        "5. **Elevon effect on section cl_max** is ignored (the XFOIL cl_max is the "
        "clean-airfoil value); the deflected elevon changes the local cl_max. "
        "The stall ratio therefore does not penalise the elevon itself.\n"
        "6. **Stall ratio Reynolds number.** The section cl comes from the LLT at "
        f"{LLT_VELOCITY:.0f} m/s, while Re for cl_max uses V_trim at m_nominal; the "
        "actual stall occurs at V_stall (MTOW), where Re is somewhat higher. "
        "The XFOIL cl_max table is clamped outside 70k..300k.\n"
        "7. **CG budget assumptions.** Skin + ribs are lumped at the area centroid, "
        "the spar mass at its span-averaged line, and three allowances have assumed "
        "stations (linkage at servos, VTX at the camera, adhesive at the centroid). "
        "The budget total is fixed by the component list (no margin); compare "
        "`mass_total_budget_g` with the nominal mass.\n"
        "8. **Trim bracket.** If Cm does not change sign within "
        f"[{ALPHA_RANGE[0]:.0f}, {ALPHA_RANGE[1]:.0f}] deg, that delta has no trim "
        "and is reported as infeasible rather than extrapolated.\n"
    )
    with open(path, "w") as f:
        f.write("\n".join(lines))


def write_spanwise_plot(rows, extras, path, params):
    candidates = list(params["phaseB"]["candidates"].keys())
    washes = [0.0, 3.0, 5.0]
    sweep_plot = 26.0
    colors = ["tab:blue", "tab:orange", "tab:green"]

    fig, axes = plt.subplots(1, len(candidates), figsize=(5.0 * len(candidates), 4.4),
                             sharey=True)
    if len(candidates) == 1:
        axes = [axes]
    for ax, cand in zip(axes, candidates):
        for wash, color in zip(washes, colors):
            match = None
            for row, extra in zip(rows, extras):
                if (row["candidate"] == cand
                        and abs(row["sweep_le_deg"] - sweep_plot) < 1e-9
                        and abs(row["washout_deg"] - wash) < 1e-9):
                    match = (row, extra)
                    break
            if match is None:
                continue
            row, extra = match
            span = extra.get("spanwise")
            if not span:
                ax.text(0.03, 0.95 - 0.08 * washes.index(wash),
                        f"washout {wash:.0f} deg: no feasible CLmax",
                        transform=ax.transAxes, fontsize=7, color=color)
                continue
            ax.plot(span["y_over_s"], span["r"], color=color, lw=1.6,
                    label=(f"washout {wash:.0f} deg: CLmax {span['CL']:.2f}, "
                           f"delta {span['delta_deg']:.1f} deg"))
        ax.axhline(1.0, color="tab:red", ls="--", lw=1.0, label="r = 1")
        ax.set_xlabel("y / semispan")
        ax.set_title(f"{cand}: b = {params['phaseB']['candidates'][cand]['span_m']:.2f} m, "
                     f"LE sweep {sweep_plot:.0f} deg")
        ax.grid(True, alpha=0.3)
        ax.set_ylim(0.0, max(1.25, ax.get_ylim()[1]))
        ax.legend(fontsize=6.5, loc="upper left")
    axes[0].set_ylabel("r(y) = cl(y) / cl_max,2D(Re(y))")
    fig.suptitle("FW-1 Phase B: spanwise stall ratio at trimmed CLmax "
                 "(sweep 26 deg, s5010)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=160)
    plt.close(fig)


# --------------------------------------------------------------------------- #
# Iteration 2: summary, outputs and grid runner
# --------------------------------------------------------------------------- #
def sort_rows_it2(rows):
    def key(r):
        not_all = 0 if r.get("all_flags_pass") else 1
        vs = r["V_stall_ms"] if finite(r["V_stall_ms"]) else float("inf")
        ld = r["LD_cruise_extra_cd0"] if finite(r["LD_cruise_extra_cd0"]) else -float("inf")
        return (not_all, vs, -ld)
    return sorted(rows, key=key)


def flag_counts_it2(rows):
    def count(name):
        return sum(1 for r in rows if r[name])
    return dict(
        n=len(rows),
        F1=count("f1_vstall_ok"),
        F1_relaxed=count("f1_relaxed_vstall_ok"),
        F2=count("f2_cruise_delta_ok"),
        F3=count("f3_authority_ok"),
        F4=count("f4_neg_stall_ok"),
        F5=count("f5_stall_onset_ok"),
        all_pass=count("all_flags_pass"),
    )


def write_markdown_it2(rows, path, params, n_workers, runtime_s, resolution):
    b = params["phaseB"]
    sorted_rows = sort_rows_it2(rows)
    fc = flag_counts_it2(rows)
    lines = []
    lines.append("# FW-1 Phase B iteration 2 -- relaxed brackets, hard elevon limit\n")
    lines.append(
        f"Grid: candidates {list(IT2_CANDIDATES)} x sweep {list(IT2_SWEEPS)} deg "
        f"x washout {list(IT2_WASHOUTS)} deg x SM {list(IT2_SMS)} % = {len(rows)} points. "
        f"Mass: nominal {b['mass_nominal_kg']:.2f} kg, MTOW {b['mass_mtow_kg']:.2f} kg. "
        f"Runtime {runtime_s:.0f} s on {n_workers} workers, LLT "
        f"{resolution} panels/section.\n"
    )
    lines.append("## Methods (differences from iteration 1)\n")
    lines.append(
        f"- **Trim bracket**: alpha in [{IT2_ALPHA_RANGE[0]:.0f}, "
        f"{IT2_ALPHA_RANGE[1]:.0f}] deg, {TRIM_ITERS} bisection steps.\n"
        f"- **Elevon grid**: {list(IT2_DELTA_GRID)} deg, refined by bisection to "
        f"{DELTA_REFINE_TOL_DEG} deg. **Hard design limit delta >= "
        f"{IT2_DELTA_HARD_MIN:.0f} deg** (requirements.elevon_deflection_deg.pitch_up "
        f"= 20) for CLmax_trim; the delta = {IT2_DELTA_INFO_ONLY:.0f} deg result is "
        "reported separately for information only.\n"
        f"- **LLT mesh**: {resolution} panels per section "
        f"({6 * resolution} per half), NeuralFoil model_size=\"large\".\n"
        "- **Stall ratio Re** uses the ACTUAL trim speed at mass_mtow, "
        "`V = sqrt(2 m_mtow g / (rho S CL_trim))`, not the nominal-mass speed. "
        "The section cl distribution still comes from the LLT solution (cl is "
        "speed-invariant in the incompressible LLT).\n"
        f"- **Tip negative-stall check** at CL = {IT2_NEG_CHECK_CL:.2f}: "
        "min over the span of cl(y)/cl_min_2D(Re), with cl_min_2D the most negative "
        "converged cl of the s5010 polar (cl_min = -0.467/-0.362/-0.436/-0.495 at "
        "Re = 70k/120k/200k/300k, log-Re interpolation). Both numbers are negative, "
        "so the critical section is the largest ratio; flag if > "
        f"{IT2_NEG_CHECK_RATIO:.1f}. Re at the MTOW speed (conservative).\n"
        "- **CL-target deflections**: secant solve on the trimmed CL at CL = "
        f"{IT2_TARGET_CLS[0]:.2f}, {IT2_TARGET_CLS[1]:.2f}, {IT2_TARGET_CLS[2]:.2f} "
        "(nominal mass). Pitch authority margin = delta_trim(CL 0.50) - "
        f"({IT2_DELTA_HARD_MIN:.0f} deg).\n"
        "- **Battery pod**: battery footprint x_batt +/- 54 mm clipped to "
        "[0, c_root]; thickness of the s5010 scaled to c_root; "
        "`pod_height_needed = 26 + 2*1.2 - min_thickness` [mm] (given constants). "
        "Any footprint part ahead of the root LE is reported as length ahead of LE.\n"
        "- **Flags**: F1 V_stall(MTOW, delta >= -20) <= "
        f"{IT2_VSTALL_REQ_MS:.1f} m/s (relaxed {IT2_VSTALL_RELAXED_MS:.1f} reported); "
        f"F2 |delta_cruise| <= {IT2_CRUISE_DELTA_MAX_DEG:.0f} deg; "
        f"F3 pitch authority margin >= {IT2_AUTHORITY_MIN_DEG:.0f} deg; "
        f"F4 tip negative-stall ratio <= {IT2_NEG_CHECK_RATIO:.1f}; "
        f"F5 stall onset y/semispan <= {IT2_STALL_ONSET_MAX_Y_OVER_S:.1f}.\n"
    )

    lines.append("## Flag counts (of {})\n".format(fc["n"]))
    lines.append(f"- F1 V_stall <= {IT2_VSTALL_REQ_MS:.1f} m/s: {fc['F1']}")
    lines.append(f"- F1 relaxed V_stall <= {IT2_VSTALL_RELAXED_MS:.1f} m/s: "
                 f"{fc['F1_relaxed']}")
    lines.append(f"- F2 |delta_cruise| <= {IT2_CRUISE_DELTA_MAX_DEG:.0f} deg: {fc['F2']}")
    lines.append(f"- F3 pitch authority margin >= {IT2_AUTHORITY_MIN_DEG:.0f} deg: "
                 f"{fc['F3']}")
    lines.append(f"- F4 tip negative-stall ratio <= {IT2_NEG_CHECK_RATIO:.1f}: "
                 f"{fc['F4']}")
    lines.append(f"- F5 stall onset y/s <= {IT2_STALL_ONSET_MAX_Y_OVER_S:.1f}: "
                 f"{fc['F5']}")
    lines.append(f"- **All five flags pass: {fc['all_pass']}**\n")

    lines.append("## Top 20 (all-flags-pass first, then V_stall ascending, "
                 "then L/D descending)\n")
    header = (
        "| # | cand | sweep | wash | SM [%] | x_cg [mm] | x_np [mm] | CLmax | "
        "delta@CLmax | limit reason | V_stall [m/s] | stall y/s | delta_cruise | "
        "L/D+CD0 | delta@CL.50 | margin [deg] | neg-stall ratio | x_batt [mm] | "
        "pod [mm] | F1 F2 F3 F4 F5 | all |"
    )
    lines.append(header)
    lines.append("|" + "---|" * (header.count("|") - 1))
    for i, r in enumerate(sorted_rows[:20], 1):
        marks = " ".join(
            "Y" if r[k] else "n"
            for k in ("f1_vstall_ok", "f2_cruise_delta_ok", "f3_authority_ok",
                      "f4_neg_stall_ok", "f5_stall_onset_ok")
        )
        lines.append(
            f"| {i} | {r['candidate']} | {r['sweep_le_deg']:.0f} | "
            f"{r['washout_deg']:.0f} | {r['SM_pct']:.0f} | {fmt(r['x_cg_mm'], 1)} | "
            f"{fmt(r['x_np_vlm_mm'], 1)} | {fmt(r['CLmax_trim'], 3)} | "
            f"{fmt(r['delta_at_CLmax_deg'], 1)} | {r['clmax_limit_reason']} | "
            f"{fmt(r['V_stall_ms'], 2)} | {fmt(r['stall_onset_y_over_s'], 2)} | "
            f"{fmt(r['delta_cruise_deg'], 1)} | {fmt(r['LD_cruise_extra_cd0'], 2)} | "
            f"{fmt(r['delta_trim_CL050_deg'], 1)} | "
            f"{fmt(r['pitch_authority_margin_deg'], 1)} | "
            f"{fmt(r['neg_stall_ratio'], 2)} | {fmt(r['x_batt_mm'], 1)} | "
            f"{fmt(r['pod_height_needed_mm'], 1)} | {marks} | "
            f"{'PASS' if r['all_flags_pass'] else '-'} |"
        )
    lines.append("\nAll 120 rows with every field are in "
                 "`phaseB_longitudinal_it2.csv`.\n")

    # Aggregate diagnostics
    reasons = {}
    for r in rows:
        key = str(r["clmax_limit_reason"]).split(" (")[0]
        reasons[key] = reasons.get(key, 0) + 1
    vs = [r["V_stall_ms"] for r in rows if finite(r["V_stall_ms"])]
    lds = [r["LD_cruise_extra_cd0"] for r in rows
           if finite(r["LD_cruise_extra_cd0"])]
    margins = [r["pitch_authority_margin_deg"] for r in rows
               if finite(r["pitch_authority_margin_deg"])]
    negs = [r["neg_stall_ratio"] for r in rows if finite(r["neg_stall_ratio"])]
    pods = [r["pod_height_needed_mm"] for r in rows
            if finite(r["pod_height_needed_mm"])]
    xbs = [r["x_batt_mm"] for r in rows if finite(r["x_batt_mm"])]
    lines.append("## Aggregate diagnostics\n")
    lines.append(f"- Points: {len(rows)}; CLmax failures: "
                 f"{sum(1 for r in rows if not math.isfinite(r['CLmax_trim']))}; "
                 f"cruise failures: {sum(1 for r in rows if not r['cruise_ok'])}; "
                 f"CL(0.50) solve failures: "
                 f"{sum(1 for r in rows if not math.isfinite(r['delta_trim_CL050_deg']))}.")
    lines.append("- CLmax limiting reason: " + ", ".join(
        f"{k} {v}" for k, v in sorted(reasons.items())) + ".")
    if vs:
        lines.append(f"- V_stall (MTOW): min {min(vs):.2f}, median "
                     f"{np.median(vs):.2f}, max {max(vs):.2f} m/s.")
    if lds:
        lines.append(f"- Cruise L/D incl. extra CD0 {CD0_EXTRA:.3f}: min "
                     f"{min(lds):.2f}, median {np.median(lds):.2f}, max {max(lds):.2f}.")
    if margins:
        lines.append(f"- Pitch authority margin: min {min(margins):.1f}, median "
                     f"{np.median(margins):.1f}, max {max(margins):.1f} deg.")
    if negs:
        lines.append(f"- Tip negative-stall ratio at CL {IT2_NEG_CHECK_CL:.2f}: min "
                     f"{min(negs):.2f}, median {np.median(negs):.2f}, max {max(negs):.2f}.")
    if pods:
        lines.append(f"- Pod height needed: min {min(pods):.1f}, median "
                     f"{np.median(pods):.1f}, max {max(pods):.1f} mm.")
    if xbs:
        lines.append(f"- x_batt: min {min(xbs):.1f}, max {max(xbs):.1f} mm "
                     f"(SM-specific).")
    lines.append("")

    lines.append("## Limitations\n")
    lines.append(
        "1. **LLT vs VLM NP.** The LLT NP is aft of the VLM NP and the gap grows "
        "with sweep; the VLM is the validated reference and sets x_cg. The LLT NP "
        "is reported as a cross-check.\n"
        f"2. **LLT mesh.** {resolution} panels/section; the NP and trim CL still "
        "shift by a few mm / a few hundredths of CL with further refinement.\n"
        "3. **VLM CL0** (camber line) is much lower than the 2D viscous CL0; the "
        "VLM is used only for x_np and CL_alpha.\n"
        "4. **Twist axis** is the leading edge in AeroSandbox, not the quarter "
        "chord (~3 mm tip offset, ~0.3 deg equivalent dihedral).\n"
        "5. **Elevon cl_max.** The XFOIL cl_max/cl_min are clean-airfoil values; "
        "the deflected elevon changes the local cl_max and the hinge-line flow. "
        "This is not modelled.\n"
        "6. **Stall Re.** Re uses the MTOW trim speed but the cl distribution is "
        "from the 13 m/s LLT solution (cl is speed-invariant in the LLT; the "
        "NeuralFoil Re effect on the distribution is neglected). XFOIL cl_max and "
        "cl_min are clamped outside Re 70k..300k.\n"
        "7. **cl_min definition.** The XFOIL polars only span alpha about -6..+16 "
        "deg, so cl_min is the most negative converged point of the polar "
        "(-0.36..-0.50), not a true negative-stall limit; the negative-stall ratio "
        "is therefore indicative.\n"
        "8. **CG budget assumptions** are unchanged from iteration 1 (skin+ribs at "
        "the area centroid, spar at the span-averaged 0.30c line, assumed allowance "
        "stations). The pod height uses the given 26 mm inner height + 2 x 1.2 mm "
        "shell, compared with the full airfoil thickness at the battery station; a "
        "negative value means the airfoil is already thicker than the pod needs.\n"
        "9. **Trim bracket** is [-4, 18] deg; if Cm does not change sign the delta "
        "is reported infeasible rather than extrapolated.\n"
    )
    with open(path, "w") as f:
        f.write("\n".join(lines))


def write_spanwise_plot_it2(rows, extras, path, params):
    candidates = list(IT2_CANDIDATES)
    washes = list(IT2_PLOT_WASHOUTS)
    sweep_plot = IT2_PLOT_SWEEP
    sm_plot = IT2_PLOT_SM
    colors = ["tab:blue", "tab:orange", "tab:green"]

    fig, axes = plt.subplots(1, len(candidates), figsize=(5.0 * len(candidates), 4.4),
                             sharey=True)
    if len(candidates) == 1:
        axes = [axes]
    for ax, cand in zip(axes, candidates):
        for wash, color in zip(washes, colors):
            match = None
            for row, extra in zip(rows, extras):
                if (row.get("candidate") == cand
                        and abs(row.get("sweep_le_deg", -999) - sweep_plot) < 1e-9
                        and abs(row.get("washout_deg", -999) - wash) < 1e-9
                        and abs(row.get("SM_pct", -999) - sm_plot) < 1e-9):
                    match = (row, extra)
                    break
            if match is None:
                continue
            row, extra = match
            span = extra.get("spanwise")
            if not span:
                ax.text(0.03, 0.95 - 0.08 * washes.index(wash),
                        f"washout {wash:.0f} deg: no feasible CLmax",
                        transform=ax.transAxes, fontsize=7, color=color)
                continue
            ax.plot(span["y_over_s"], span["r"], color=color, lw=1.6,
                    label=(f"washout {wash:.0f} deg: CLmax {span['CL']:.2f}, "
                           f"delta {span['delta_deg']:.1f} deg"))
        ax.axhline(1.0, color="tab:red", ls="--", lw=1.0, label="r = 1")
        ax.set_xlabel("y / semispan")
        ax.set_title(f"{cand}: b = {params['phaseB']['candidates'][cand]['span_m']:.2f} m, "
                     f"LE sweep {sweep_plot:.0f} deg, SM {sm_plot:.0f} %")
        ax.grid(True, alpha=0.3)
        ax.set_ylim(0.0, max(1.25, ax.get_ylim()[1]))
        ax.legend(fontsize=6.5, loc="upper left")
    axes[0].set_ylabel("r(y) = cl(y) / cl_max,2D(Re(y))")
    fig.suptitle("FW-1 Phase B iteration 2: spanwise stall ratio at trimmed CLmax "
                 f"(sweep {sweep_plot:.0f} deg, SM {sm_plot:.0f} %, s5010)",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _worker_it2(task):
    cand_key, cand, sweep, wash, sm, params, resolution = task
    t0 = time.time()
    try:
        row, extra = run_point_it2(cand_key, cand, sweep, wash, sm, params,
                                   spanwise_resolution=resolution)
        row["runtime_s"] = time.time() - t0
        return row, extra
    except Exception:
        return (
            dict(
                candidate=cand_key,
                sweep_le_deg=sweep,
                washout_deg=wash,
                SM_pct=sm,
                error=traceback.format_exc(),
            ),
            {},
        )


def main_grid_it2(workers, resolution=IT2_SPANWISE_PER_SECTION):
    params = load_params()
    candidates = params["phaseB"]["candidates"]
    tasks = [
        (ck, candidates[ck], float(sw), float(wa), float(sm), params, resolution)
        for ck in IT2_CANDIDATES
        for sw in IT2_SWEEPS
        for wa in IT2_WASHOUTS
        for sm in IT2_SMS
    ]
    n_workers = workers if workers > 0 else min(len(tasks), max(1, os.cpu_count() - 1))
    print(f"Iteration 2 grid: {len(tasks)} points, {n_workers} workers, "
          f"LLT {resolution} panels/section", flush=True)
    t0 = time.time()
    rows, extras = [], []
    if n_workers == 1:
        for i, task in enumerate(tasks, 1):
            row, extra = _worker_it2(task)
            rows.append(row)
            extras.append(extra)
            print(f"[{i}/{len(tasks)}] {row.get('candidate')} "
                  f"sweep {row.get('sweep_le_deg')} wash {row.get('washout_deg')} "
                  f"SM {row.get('SM_pct')} ({time.time() - t0:.0f} s)", flush=True)
    else:
        with Pool(processes=n_workers) as pool:
            for i, (row, extra) in enumerate(pool.imap(_worker_it2, tasks), 1):
                rows.append(row)
                extras.append(extra)
                print(f"[{i}/{len(tasks)}] {row.get('candidate')} "
                      f"sweep {row.get('sweep_le_deg')} wash {row.get('washout_deg')} "
                      f"SM {row.get('SM_pct')} ({time.time() - t0:.0f} s)", flush=True)
    runtime = time.time() - t0

    errors = [r for r in rows if "error" in r]
    if errors:
        print(f"\n{len(errors)} iteration-2 grid point(s) failed:")
        for r in errors:
            print(f"\n--- {r['candidate']} sweep {r['sweep_le_deg']} "
                  f"wash {r['washout_deg']} SM {r['SM_pct']} ---\n{r['error']}")
        rows = [r for r in rows if "error" not in r]
        extras = [e for e, r in zip(extras, rows) if "error" not in r]

    if not rows:
        raise RuntimeError("no iteration-2 grid point completed; no outputs written")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    csv_path = RESULTS_DIR / "phaseB_longitudinal_it2.csv"
    md_path = RESULTS_DIR / "phaseB_longitudinal_it2.md"
    png_path = RESULTS_DIR / "phaseB_spanwise_it2.png"

    write_csv(rows, csv_path)
    print(f"Wrote {csv_path} ({len(rows)} rows)")
    write_markdown_it2(rows, md_path, params, n_workers, runtime, resolution)
    print(f"Wrote {md_path}")
    try:
        write_spanwise_plot_it2(rows, extras, png_path, params)
        print(f"Wrote {png_path}")
    except Exception:
        print("Spanwise plot failed:")
        traceback.print_exc()

    fc = flag_counts_it2(rows)
    print("\nFlag counts (of {}): F1 {} (relaxed {}), F2 {}, F3 {}, F4 {}, F5 {}, "
          "all pass {}".format(fc["n"], fc["F1"], fc["F1_relaxed"], fc["F2"],
                               fc["F3"], fc["F4"], fc["F5"], fc["all_pass"]))
    passed = sort_rows_it2(rows)
    print("\nTop 5 in sorted order:")
    for r in passed[:5]:
        print(f"  {r['candidate']} sweep {r['sweep_le_deg']:.0f} "
              f"wash {r['washout_deg']:.0f} SM {r['SM_pct']:.0f}: "
              f"V_stall {fmt(r['V_stall_ms'], 2)} m/s, "
              f"L/D+ {fmt(r['LD_cruise_extra_cd0'], 2)}, "
              f"delta_c {fmt(r['delta_cruise_deg'], 1)} deg, "
              f"margin {fmt(r['pitch_authority_margin_deg'], 1)} deg, "
              f"neg ratio {fmt(r['neg_stall_ratio'], 2)}, "
              f"all pass {r['all_flags_pass']}")
    print(f"Total runtime {runtime:.0f} s on {n_workers} workers")


def it2_sanity(resolution=IT2_SPANWISE_PER_SECTION):
    params = load_params()
    cand_key, sweep, wash, sm = "P3", 30.0, 6.0, 6.0
    cand = params["phaseB"]["candidates"][cand_key]
    print("=" * 78)
    print(f"Iteration-2 check point: {cand_key}, sweep {sweep:.0f} deg, "
          f"washout {wash:.0f} deg, SM {sm:.0f} %")
    print("=" * 78)
    row, extra = run_point_it2(cand_key, cand, sweep, wash, sm, params,
                               spanwise_resolution=resolution)
    print("\nGeometry and stability:")
    print(f"  MAC {row['MAC_mm']:.1f} mm, x_np VLM {row['x_np_vlm_mm']:.1f} mm, "
          f"x_cg {row['x_cg_mm']:.1f} mm")
    print(f"  x_np LLT {row['x_np_llt_mm']:.1f} mm, dNP "
          f"{row['dx_np_llt_minus_vlm_mm']:+.1f} mm")
    print(f"  trim0: ok {row['trim0_ok']}, alpha {fmt(row['trim0_alpha_deg'], 2)} deg, "
          f"CL {fmt(row['CL_trim0'], 4)}, V {fmt(row['V_trim0_ms'], 1)} m/s")
    print("\nCLmax / stall:")
    print(f"  CLmax {fmt(row['CLmax_trim'], 3)} at delta "
          f"{fmt(row['delta_at_CLmax_deg'], 1)} deg, reason: {row['clmax_limit_reason']}")
    print(f"  stall onset y/s {fmt(row['stall_onset_y_over_s'], 2)}, max r "
          f"{fmt(row['stall_max_r'], 3)}, Re_min {fmt(row['stall_Re_min'], 0)}, "
          f"Re<70k {row['stall_Re_below_70k']}")
    print(f"  V_stall {fmt(row['V_stall_ms'], 2)} m/s")
    print(f"  info only: CL at delta -25 = {fmt(row['CL_trim_at_delta25'], 3)}, "
          f"max r {fmt(row['stall_max_r_at_delta25'], 3)}, "
          f"feasible {row['delta25_feasible']}")
    print("\nCruise and control:")
    print(f"  cruise: CL {fmt(row['CL_cruise_trim'], 4)}, delta "
          f"{fmt(row['delta_cruise_deg'], 2)} deg, alpha "
          f"{fmt(row['cruise_alpha_deg'], 2)} deg, CD {fmt(row['CD_cruise'], 5)}, "
          f"L/D {fmt(row['LD_cruise'], 2)}, L/D+ "f"{fmt(row['LD_cruise_extra_cd0'], 2)}")
    print(f"  delta @ CL 0.20/0.31/0.50 = {fmt(row['delta_trim_CL020_deg'], 2)} / "
          f"{fmt(row['delta_trim_CL031_deg'], 2)} / "
          f"{fmt(row['delta_trim_CL050_deg'], 2)} deg")
    print(f"  pitch authority margin = {fmt(row['pitch_authority_margin_deg'], 2)} deg")
    print(f"  neg-stall at CL {row['neg_stall_CL']:.2f}: ratio "
          f"{fmt(row['neg_stall_ratio'], 3)} at y/s "
          f"{fmt(row['neg_stall_y_over_s'], 2)}, Re_min "
          f"{fmt(row['neg_stall_Re_min'], 0)}")
    print("\nCG / battery:")
    print(f"  airframe {row['airframe_mass_g']:.1f} g, total budget "
          f"{row['mass_total_budget_g']:.1f} g")
    print(f"  x_batt {row['x_batt_mm']:.1f} mm, front {row['battery_front_mm']:.1f} mm, "
          f"ahead of LE {row['battery_ahead_of_le_mm']:.1f} mm")
    print(f"  footprint min thickness {row['footprint_min_thickness_mm']:.1f} mm, "
          f"pod height needed {row['pod_height_needed_mm']:.1f} mm")
    print("\nFlags: F1 {} (relaxed {}), F2 {}, F3 {}, F4 {}, F5 {}, all {}"
          .format(row['f1_vstall_ok'], row['f1_relaxed_vstall_ok'],
                  row['f2_cruise_delta_ok'], row['f3_authority_ok'],
                  row['f4_neg_stall_ok'], row['f5_stall_onset_ok'],
                  row['all_flags_pass']))
    print(f"  tags: {row['flags']}")
    print("\nDelta sweep (hard limit -20 deg):")
    for d in extra["delta_results"]:
        print(f"  delta {d['delta_deg']:>6.1f}: trim {str(d['trim_ok']):>5}, "
              f"alpha {fmt(d['alpha_deg'], 2):>7}, CL {fmt(d['CL'], 3):>7}, "
              f"max r {fmt(d['max_r'], 3):>6}, y/s {fmt(d['stall_y_over_s'], 2):>5}, "
              f"feasible {str(d['feasible']):>5}"
              + (f"  {d['stall_reason']}" if d['stall_reason'] else ""))
    print("=" * 78)
    return row, extra


# --------------------------------------------------------------------------- #
# Sanity point and diagnostics
# --------------------------------------------------------------------------- #
def _print_delta_table(extra):
    print("\nElevon sweep at the sanity point (x_cg = SM 8 %):")
    print(f"{'delta [deg]':>11} {'trim':>6} {'alpha [deg]':>11} {'CL_trim':>8} "
          f"{'V_trim [m/s]':>12} {'max r':>7} {'y/s @max r':>10} {'feasible':>8}")
    for d in extra["delta_results"]:
        print(f"{d['delta_deg']:>11.1f} {str(d['trim_ok']):>6} "
              f"{fmt(d['alpha_deg'], 2):>11} {fmt(d['CL'], 3):>8} "
              f"{fmt(d['V_trim'], 2):>12} {fmt(d['max_r'], 3):>7} "
              f"{fmt(d['stall_y_over_s'], 2):>10} {str(d['feasible']):>8}"
              + (f"   {d['stall_reason']}" if d['stall_reason'] else ""))


def sanity():
    params = load_params()
    airfoil = load_airfoil()
    clmax_table = load_clmax_table()
    rho = float(params["env"]["rho_kgm3"])
    g = float(params["env"]["g_ms2"])
    cand_key = "P2"
    sweep, wash = 26.0, 3.0
    cand = params["phaseB"]["candidates"][cand_key]

    print("=" * 78)
    print(f"Sanity point: {cand_key}, LE sweep {sweep:.0f} deg, washout {wash:.0f} deg")
    print("=" * 78)

    row, extra = run_point(cand_key, cand, sweep, wash, params)
    geo = geometry(cand_key, cand, sweep, wash)

    print("\nGeometry:")
    print(f"  c_root {row['c_root_mm']:.1f} mm, c_tip {row['c_tip_mm']:.1f} mm, "
          f"AR {row['AR']:.3f}, MAC {row['MAC_mm']:.1f} mm")
    print(f"  y_MAC {row['y_MAC_mm']:.1f} mm, x_LE,MAC {row['x_LE_MAC_mm']:.1f} mm")

    print("\nVLM (wing alone, s5010 camber, no elevon):")
    print(f"  CL_alpha = {row['CL_alpha_per_rad']:.3f} 1/rad, "
          f"dCm/dCL = {row['dCm_dCL_vlm']:.4f}")
    print(f"  x_np = {row['x_np_vlm_mm']:.1f} mm aft of root LE, "
          f"Cm about NP = {row['Cm_about_np_vlm']:.4f}")
    print(f"  x_cg (SM 6/8/10 %) = {row['x_cg_sm6_mm']:.1f} / "
          f"{row['x_cg_sm8_mm']:.1f} / {row['x_cg_sm10_mm']:.1f} mm")

    print("\nLiftingLine NP cross-check:")
    print(f"  x_np LLT = {row['x_np_llt_mm']:.1f} mm, "
          f"VLM = {row['x_np_vlm_mm']:.1f} mm, "
          f"Delta = {row['dx_np_llt_minus_vlm_mm']:+.1f} mm")

    x_cg = 0.001 * row["x_cg_sm8_mm"]
    print("\nCm(alpha) about x_cg, elevon at 0 (LLT, x_ref = x_cg):")
    cm_alphas = []
    for a in VLM_ALPHAS:
        _, res = llt_run(geo, airfoil, 0.0, a, x_cg)
        cm_alphas.append(sc(res["Cm"]))
        print(f"  alpha {a:+.0f} deg: Cm = {cm_alphas[-1]:+.5f}")
    slope_cm_alpha = float(np.polyfit(np.array(VLM_ALPHAS), np.array(cm_alphas), 1)[0])
    print(f"  dCm/dalpha = {slope_cm_alpha:+.6f} 1/deg")

    # VLM moment transfer to x_cg: Cm(x_cg) = Cm(root LE) + (x_cg/MAC) CL
    # (verified numerically; moving the reference aft increases Cm by dx/c * CL).
    vlm = run_vlm(geo, airfoil)
    cm_cg_vlm = vlm["Cm"] + (x_cg / geo["mac_m"]) * vlm["CL"]
    slope_vlm = float(np.polyfit(np.radians(np.array(VLM_ALPHAS)), cm_cg_vlm, 1)[0])
    print(f"  VLM dCm/dalpha about x_cg = {slope_vlm:+.6f} 1/rad "
          f"(moment transfer from root LE)")

    print("\nTrim at elevon 0:")
    print(f"  trim ok: {row['trim0_ok']}, alpha = {fmt(row['trim0_alpha_deg'], 3)} deg, "
          f"CL_trim0 = {fmt(row['CL_trim0'], 4)}, "
          f"V_trim0 = {fmt(row['V_trim0_ms'], 2)} m/s")

    _print_delta_table(extra)

    print("\nCLmax / stall:")
    print(f"  CLmax_trim = {fmt(row['CLmax_trim'], 3)} at delta = "
          f"{fmt(row['delta_at_CLmax_deg'], 1)} deg ({row['clmax_limit_reason']})")
    print(f"  stall onset y/semispan = {fmt(row['stall_onset_y_over_s'], 2)}, "
          f"max r = {fmt(row['stall_max_r'], 3)}, Re_min = {fmt(row['stall_Re_min'], 0)}")
    print(f"  V_stall (MTOW) = {fmt(row['V_stall_ms'], 2)} m/s")

    print("\nCruise:")
    print(f"  CL_target = {fmt(row['CL_cruise_target'], 4)}, "
          f"CL_trim = {fmt(row['CL_cruise_trim'], 4)}, "
          f"delta_cruise = {fmt(row['delta_cruise_deg'], 2)} deg, "
          f"alpha = {fmt(row['cruise_alpha_deg'], 2)} deg")
    print(f"  CD = {fmt(row['CD_cruise'], 5)} "
          f"(inviscid {fmt(row['CDi_cruise'], 5)}, profile {fmt(row['CD_profile_cruise'], 5)})")
    print(f"  L/D = {fmt(row['LD_cruise'], 2)}; with extra CD0 {CD0_EXTRA:.3f}: "
          f"{fmt(row['LD_cruise_extra_cd0'], 2)}")

    print("\nCG budget:")
    print(f"  airframe {row['airframe_mass_g']:.1f} g "
          f"(skin {row['skin_mass_g']:.1f}, ribs {row['ribs_mass_g']:.1f}, "
          f"spar {row['spar_mass_g']:.1f})")
    print(f"  area centroid x = {row['x_airframe_centroid_mm']:.1f} mm, "
          f"spar line x = {row['x_spar_line_mm']:.1f} mm")
    print(f"  components without battery {row['mass_components_no_battery_g']:.1f} g, "
          f"total {row['mass_total_budget_g']:.1f} g")
    print(f"  x_batt SM 6/8/10 % = {row['x_batt_sm6_mm']:.1f} / "
          f"{row['x_batt_sm8_mm']:.1f} / {row['x_batt_sm10_mm']:.1f} mm")
    print(f"  battery front (SM 8 %) = {row['battery_front_sm8_mm']:.1f} mm; "
          f"long nose needed: {row['long_nose_needed']}")

    # ---- VP / NP sweep investigation
    print("\nNP investigation: sweep dependence (P2, washout 3, VLM 24x10 vs LLT 25/half):")
    print(f"{'sweep [deg]':>11} {'x_np VLM [mm]':>14} {'x_np LLT [mm]':>14} "
          f"{'Delta [mm]':>11}")
    for sw in (0.0, 10.0, 18.0, 26.0, 30.0):
        g_s = geometry(cand_key, cand, sw, wash)
        np_v = run_vlm(g_s, airfoil)["x_np_m"]
        np_l = llt_neutral_point(g_s, airfoil)["x_np_m"]
        print(f"{sw:>11.1f} {1000 * np_v:>14.1f} {1000 * np_l:>14.1f} "
              f"{1000 * (np_l - np_v):>+11.1f}")

    print("\nLLT mesh sensitivity (P2, sweep 26, wash 3):")
    print(f"{'panels/section':>15} {'panels/half':>12} {'x_np LLT [mm]':>14}")
    for n in (2, 3, 5, 8):
        np_l = llt_neutral_point(geo, airfoil, spanwise_resolution=n)["x_np_m"]
        print(f"{n:>15} {5 * n:>12} {1000 * np_l:>14.1f}")

    print("\nVLM mesh sensitivity (P2, sweep 26, wash 3):")
    print(f"{'span/half':>10} {'chord':>7} {'x_np VLM [mm]':>14}")
    for n_span, n_chord in ((12, 10), (24, 10), (48, 10)):
        wing = asb.Wing(
            name="mesh", symmetric=True,
            xsecs=[
                asb.WingXSec(xyz_le=[0, 0, 0], chord=geo["c_root_m"], twist=0.0,
                             airfoil=airfoil),
                asb.WingXSec(xyz_le=[geo["semispan_m"] * geo["tan_sweep"],
                                     geo["semispan_m"], 0.0],
                             chord=geo["c_tip_m"], twist=-geo["washout_deg"],
                             airfoil=airfoil),
            ],
        )
        ap = asb.Airplane(name="mesh", xyz_ref=[0, 0, 0], wings=[wing],
                          s_ref=geo["S_m2"], c_ref=geo["mac_m"], b_ref=geo["span_m"])
        cls, cms = [], []
        for a in VLM_ALPHAS:
            op = asb.OperatingPoint(velocity=VLM_VELOCITY, alpha=a)
            v = asb.VortexLatticeMethod(airplane=ap, op_point=op, xyz_ref=[0, 0, 0],
                                        spanwise_resolution=n_span,
                                        chordwise_resolution=n_chord,
                                        align_trailing_vortices_with_wind=True)
            res = v.run()
            cls.append(sc(res["CL"]))
            cms.append(sc(res["Cm"]))
        dcm = float(np.polyfit(np.array(cls), np.array(cms), 1)[0])
        print(f"{n_span:>10} {n_chord:>7} {-dcm * geo['mac_m'] * 1000:>14.1f}")

    print("\nSanity checks:")
    print(f"  [{'PASS' if slope_cm_alpha < 0 else 'FAIL'}] "
          f"Cm(alpha) slope about x_cg is negative ({slope_cm_alpha:+.5f} 1/deg)")
    print(f"  [{'PASS' if row['trim0_ok'] and row['CL_trim0'] > 0 else 'FAIL'}] "
          f"CL_trim0 is positive ({fmt(row['CL_trim0'], 4)})")
    dnp = row["dx_np_llt_minus_vlm_mm"]
    print(f"  [{'PASS' if abs(dnp) <= 10 else 'NOTE'}] "
          f"NP LLT - VLM = {dnp:+.1f} mm (criterion +/-10 mm)")
    print("=" * 78)
    return row, extra


# --------------------------------------------------------------------------- #
# Full grid
# --------------------------------------------------------------------------- #
def _worker(task):
    cand_key, cand, sweep, wash, params = task
    t0 = time.time()
    try:
        row, extra = run_point(cand_key, cand, sweep, wash, params)
        row["runtime_s"] = time.time() - t0
        return row, extra
    except Exception:
        return (
            dict(
                candidate=cand_key,
                sweep_le_deg=sweep,
                washout_deg=wash,
                error=traceback.format_exc(),
            ),
            {},
        )


def main_grid(workers):
    params = load_params()
    pb = params["phaseB"]
    tasks = [
        (ck, cand, float(sw), float(wa), params)
        for ck, cand in pb["candidates"].items()
        for sw in pb["sweep_le_deg_grid"]
        for wa in pb["washout_deg_grid"]
    ]
    n_workers = workers if workers > 0 else min(len(tasks), max(1, os.cpu_count() - 1))
    print(f"Grid: {len(tasks)} points, {n_workers} workers", flush=True)
    t0 = time.time()
    rows, extras = [], []
    if n_workers == 1:
        for i, task in enumerate(tasks, 1):
            row, extra = _worker(task)
            rows.append(row)
            extras.append(extra)
            print(f"[{i}/{len(tasks)}] {row.get('candidate')} "
                  f"sweep {row.get('sweep_le_deg')} wash {row.get('washout_deg')} "
                  f"({time.time() - t0:.0f} s)", flush=True)
    else:
        with Pool(processes=n_workers) as pool:
            for i, (row, extra) in enumerate(pool.imap(_worker, tasks), 1):
                rows.append(row)
                extras.append(extra)
                print(f"[{i}/{len(tasks)}] {row.get('candidate')} "
                      f"sweep {row.get('sweep_le_deg')} wash {row.get('washout_deg')} "
                      f"({time.time() - t0:.0f} s)", flush=True)
    runtime = time.time() - t0

    errors = [r for r in rows if "error" in r]
    if errors:
        print(f"\n{len(errors)} grid point(s) failed:")
        for r in errors:
            print(f"\n--- {r['candidate']} sweep {r['sweep_le_deg']} "
                  f"wash {r['washout_deg']} ---\n{r['error']}")
        rows = [r for r in rows if "error" not in r]
        extras = [e for e, r in zip(extras, rows) if "error" not in r]

    if not rows:
        raise RuntimeError("no grid point completed; no outputs written")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    csv_path = RESULTS_DIR / "phaseB_longitudinal.csv"
    md_path = RESULTS_DIR / "phaseB_longitudinal.md"
    png_path = RESULTS_DIR / "phaseB_spanwise.png"

    write_csv(rows, csv_path)
    print(f"Wrote {csv_path} ({len(rows)} rows)")
    write_markdown(rows, md_path, params, n_workers, runtime)
    print(f"Wrote {md_path}")
    try:
        write_spanwise_plot(rows, extras, png_path, params)
        print(f"Wrote {png_path}")
    except Exception:
        print("Spanwise plot failed:")
        traceback.print_exc()

    # Console summary
    print("\nSummary:")
    for cand in params["phaseB"]["candidates"]:
        sub = [r for r in rows if r["candidate"] == cand]
        if not sub:
            continue
        vs = [r["V_stall_ms"] for r in sub if math.isfinite(r["V_stall_ms"])]
        lds = [r["LD_cruise_extra_cd0"] for r in sub if math.isfinite(r["LD_cruise_extra_cd0"])]
        print(f"  {cand}: {len(sub)} points, "
              f"V_stall {min(vs):.2f}..{max(vs):.2f} m/s, "
              f"L/D(extra CD0) {min(lds):.2f}..{max(lds):.2f}, "
              f"x_batt(SM8) {min(r['x_batt_sm8_mm'] for r in sub):.1f}.."
              f"{max(r['x_batt_sm8_mm'] for r in sub):.1f} mm")
    print(f"Total runtime {runtime:.0f} s on {n_workers} workers")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sanity", action="store_true",
                        help="run and diagnose the single P2 / sweep 26 / washout 3 point")
    parser.add_argument("--workers", type=int, default=0,
                        help="worker processes for the full grid (0 = auto)")
    parser.add_argument("--it2", action="store_true",
                        help="run the iteration-2 grid (writes *_it2 outputs)")
    parser.add_argument("--it2-sanity", action="store_true",
                        help="run the iteration-2 check point P3/30/6/SM6")
    parser.add_argument("--it2-resolution", type=int, default=IT2_SPANWISE_PER_SECTION,
                        help="LLT panels per section for iteration 2 (default 8)")
    args = parser.parse_args()

    if args.it2_sanity:
        it2_sanity(resolution=args.it2_resolution)
    elif args.it2:
        main_grid_it2(args.workers, resolution=args.it2_resolution)
    elif args.sanity:
        sanity()
    else:
        main_grid(args.workers)


if __name__ == "__main__":
    main()
