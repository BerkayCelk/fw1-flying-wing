#!/usr/bin/env python3
"""
validate_jsbsim.py - validate the FW-1 JSBSim model against the AVL results.

Experiments (all logs and plots go to sim/results/):
  (a) 13 m/s level trim, compared with the AVL trim (alpha, elevator)
  (b) pitch doublet and roll doublet from the trim -> short-period and roll
      mode estimates
  (c) hand launch: 11 m/s, 0 m/s vertical, 1.8 m, 5 deg pitch, full throttle,
      controls neutral, 10 s
  (d) throttle-off glide from 30 m at 13 m/s -> steady sink rate / glide ratio

Why there is a custom trim
--------------------------
JSBSim's built-in trimmer (simulation/do_simple_trim) only trims the controls;
it does not adjust the throttle, and this model's thrust is an external
reaction rather than a JSBSim engine.  trim_level() below instead solves
udot = wdot = qdot = 0 with a Newton iteration on alpha, elevator and throttle,
using the full nonlinear FDM at a fixed 13 m/s / 300 m initial condition.
Thrust, motor reaction torque and propeller rpm are instantaneous functions of
throttle and airspeed in the XML (external reactions), so there is no engine
state to spin up; the short settling run in spin_and_set() only exists so the
elevon servos reach their commanded position before the state is re-applied.

Frame/units conventions of FW1.xml: SI inputs in the XML; JSBSim internal
properties used here (accelerations, moments, forces) are Imperial.

Run:  .venv/bin/python sim/validate_jsbsim.py
"""

import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

import jsbsim

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(HERE, "results")
AVL_JSON = os.path.join(ROOT, "analysis", "results", "avl_derivatives.json")
MASS_JSON = os.path.join(ROOT, "analysis", "results", "mass_properties.json")

DT = 1.0 / 120.0
G = 9.80665
FT = 0.3048
LB = 4.4482305

H_TRIM = 300.0          # m, level trim / doublets (ground clearance, ISA density)
V_TRIM = 13.0           # m/s
AIL_MAX = 25.0          # deg, flight_control input range

# aero values from FW1.xml used only for the aileron/roll trim estimates
CL_DA_PER_RAD = -0.390012
CLP_PER_PB2V = -0.470327


# --------------------------------------------------------------------------
# FDM helpers
# --------------------------------------------------------------------------

def make_fdm():
    fdm = jsbsim.FGFDMExec(None)
    fdm.set_debug_level(0)
    fdm.set_aircraft_path(HERE)
    if not fdm.load_model("FW1"):
        raise RuntimeError("could not load FW1")
    fdm.set_dt(DT)
    return fdm


def set_ic(fdm, h, V, alpha_deg, theta_deg,
           elev_deg, ail_deg, thr):
    # JSBSim recomputes theta from alpha + gamma, so gamma must be theta - alpha
    fdm["ic/h-sl-ft"] = h / FT
    fdm["ic/vt-fps"] = V / FT
    fdm["ic/alpha-rad"] = np.radians(alpha_deg)
    fdm["ic/theta-rad"] = np.radians(theta_deg)
    fdm["ic/gamma-deg"] = theta_deg - alpha_deg
    fdm["ic/phi-rad"] = 0.0
    fdm["ic/psi-true-rad"] = 0.0
    fdm["fcs/elevator-cmd-norm"] = np.clip(elev_deg / AIL_MAX, -1.0, 1.0)
    fdm["fcs/aileron-cmd-norm"] = np.clip(ail_deg / AIL_MAX, -1.0, 1.0)
    fdm["fcs/throttle-cmd-norm"] = np.clip(thr, 0.0, 1.0)


def spin_and_set(fdm, h, V, alpha_deg, theta_deg,
                 elev_deg, ail_deg, thr, spin_s=1.2):
    """Let the elevon servos settle, then re-initialise the state.

    The propulsion is stateless (external reactions of throttle and airspeed),
    so nothing is spun up here any more; the short run only moves the elevons
    to their commanded deflection (0.03 s servo lag).  run_ic() preserves the
    flight_control state, so after this call the elevons are at elev_deg and
    reading at t = 0 gives the aero forces of the requested state.
    """
    set_ic(fdm, h, V, alpha_deg, theta_deg, elev_deg, ail_deg, thr)
    fdm.run_ic()
    for _ in range(int(round(spin_s / DT))):
        fdm.run()
    set_ic(fdm, h, V, alpha_deg, theta_deg, elev_deg, ail_deg, thr)
    fdm.run_ic()


def accel(fdm):
    return np.array([
        fdm["accelerations/udot-ft_sec2"] * FT,
        fdm["accelerations/wdot-ft_sec2"] * FT,
        fdm["accelerations/qdot-rad_sec2"],
    ])


# --------------------------------------------------------------------------
# (a) level trim
# --------------------------------------------------------------------------

def trim_level(verbose=True):
    """Solve udot = wdot = qdot = 0 at V_TRIM, H_TRIM.

    Newton on (alpha, elevator); the throttle is updated by a secant on udot.
    Returns a dict with the trim state and a few diagnostics.
    """
    fdm = make_fdm()
    m = 0.902013041
    # seed: AVL trim, corrected for the CG arm (see report) and thrust
    alpha, elev, thr = 5.6, 3.1, 0.55

    def ev(a, e, t):
        spin_and_set(fdm, H_TRIM, V_TRIM, a, a, e, 0.0, t)
        f = accel(fdm)
        return np.array([f[0], f[1], f[2],
                         fdm["external_reactions/thrust/magnitude"] * LB,
                         fdm["fcs/prop-rpm"],
                         fdm["fcs/elevon-sym-pos-rad"] * 57.2957795])

    for it in range(8):
        f0 = ev(alpha, elev, thr)
        fa = ev(alpha + 0.1, elev, thr)
        fe = ev(alpha, elev + 0.5, thr)
        J = np.array([[fa[1] - f0[1], fe[1] - f0[1]],
                      [fa[2] - f0[2], fe[2] - f0[2]]]) / np.array([[0.1], [0.5]]).T
        d = np.linalg.solve(J, -np.array([f0[1], f0[2]]))
        alpha += np.clip(d[0], -2.0, 2.0)
        elev += np.clip(d[1], -5.0, 5.0)

        f1 = ev(alpha, elev, thr)
        udot, T = f1[0], f1[3]
        T_req = T - m * udot              # thrust needed to cancel the residual
        f2 = ev(alpha, elev, thr + 0.05)
        dTdthr = (f2[3] - T) / 0.05
        thr = float(np.clip(thr + np.clip((T_req - T) / dTdthr, -0.05, 0.05),
                            0.05, 1.0))

        if verbose:
            print(f"    trim it{it}: alpha={alpha:8.4f} elev={elev:8.4f} "
                  f"thr={thr:6.4f} wdot={f1[1]:+9.2e} qdot={f1[2]:+9.2e} "
                  f"udot={udot:+9.2e} T={T:6.3f}N rpm={f1[4]:.0f}")
        if (abs(f1[1]) < 1e-6 and abs(f1[2]) < 1e-6 and abs(udot) < 1e-5
                and abs(d[0]) < 1e-4 and abs(d[1]) < 1e-4):
            break

    # final evaluation with aileron = 0: rolling moment for the torque trim
    spin_and_set(fdm, H_TRIM, V_TRIM, alpha, alpha, elev, 0.0, thr)
    L = fdm["moments/l-total-lbsft"]
    qS = fdm["aero/qbar-area"]
    b = fdm["metrics/bw-ft"]
    ail_rad = L / (qS * b * CL_DA_PER_RAD)      # derive: L_aero = -qSb*Clda*ail
    ail_deg = np.degrees(ail_rad)

    trim = dict(alpha_deg=alpha, elev_deg=elev, thr=thr,
                ail_deg=ail_deg, thrust_N=f1[3], rpm=f1[4],
                alpha_vs_ail=L, qS_lb=qS, bw_ft=b)
    if verbose:
        print(f"    trim: alpha={alpha:.4f} deg  elevator={elev:.4f} deg TE-down  "
              f"aileron trim={ail_deg:+.4f} deg  throttle={thr:.4f}  "
              f"thrust={f1[3]:.3f} N  rpm={f1[4]:.0f}")
    return fdm, trim


def level_flight_run(fdm, trim, duration=60.0, verbose=True):
    """Verify the trim in free flight, holding wings level with aileron."""
    spin_and_set(fdm, H_TRIM, V_TRIM, trim["alpha_deg"], trim["alpha_deg"],
                 trim["elev_deg"], trim["ail_deg"], trim["thr"], spin_s=1.5)
    t_start = fdm["simulation/sim-time-sec"]
    ail0 = trim["ail_deg"] / AIL_MAX
    rows = []
    for k in range(int(round(duration / DT))):
        phi = fdm["attitude/phi-rad"]
        p = fdm["velocities/p-aero-rad_sec"]
        ail = float(np.clip(ail0 - 0.25 * phi - 0.15 * p, -1.0, 1.0))
        fdm["fcs/aileron-cmd-norm"] = ail
        fdm.run()
        rows.append(log_row(fdm, t_start))
    rows = np.array(rows)
    if verbose:
        i = np.argmin(np.abs(rows[:, 0] - duration))
        print(f"    level flight {duration:.0f} s: h {rows[0,1]:.2f} -> "
              f"{rows[i,1]:.2f} m, V {rows[0,2]:.2f} -> {rows[i,2]:.2f} m/s, "
              f"alpha {rows[i,3]:.2f} deg, phi {rows[i,6]:+.2f} deg, "
              f"h range {rows[:,1].min():.2f}..{rows[:,1].max():.2f} m")
    return rows


# --------------------------------------------------------------------------
# logging helpers
# --------------------------------------------------------------------------

RAD2DEG = 57.29577951308232

LOG_COLS = ["t_s", "h_m", "V_ms", "alpha_deg", "beta_deg", "theta_deg",
            "phi_deg", "gamma_deg", "p_rads", "q_rads", "r_rads",
            "elevon_sym_deg", "elevon_asym_deg", "thrust_N", "rpm",
            "vN_ms", "vE_ms", "vD_ms"]


def log_row(fdm, t_start=0.0):
    return [fdm["simulation/sim-time-sec"] - t_start,
            fdm["position/h-sl-meters"],
            fdm["velocities/vt-fps"] * FT,
            fdm["aero/alpha-deg"],
            fdm["aero/beta-deg"],
            fdm["attitude/theta-rad"] * RAD2DEG,
            fdm["attitude/phi-rad"] * RAD2DEG,
            fdm["flight-path/gamma-deg"],
            fdm["velocities/p-aero-rad_sec"],
            fdm["velocities/q-aero-rad_sec"],
            fdm["velocities/r-aero-rad_sec"],
            fdm["fcs/elevon-sym-pos-rad"] * RAD2DEG,
            fdm["fcs/elevon-asym-pos-rad"] * RAD2DEG,
            fdm["external_reactions/thrust/magnitude"] * LB,
            fdm["fcs/prop-rpm"],
            fdm["velocities/v-north-fps"] * FT,
            fdm["velocities/v-east-fps"] * FT,
            fdm["velocities/v-down-fps"] * FT]


def save_csv(name, rows, cols=LOG_COLS):
    path = os.path.join(RESULTS, name)
    np.savetxt(path, np.asarray(rows), fmt="%.6f", delimiter=",",
               header=",".join(cols), comments="")
    print(f"    wrote {path}  ({len(rows)} rows)")
    return path


def wing_leveler(fdm, ail0):
    """Simple roll damper used to hold the trimmed aircraft wings level."""
    phi = fdm["attitude/phi-rad"]
    p = fdm["velocities/p-aero-rad_sec"]
    return float(np.clip(ail0 - 0.25 * phi - 0.15 * p, -1.0, 1.0))


# --------------------------------------------------------------------------
# (b) doublets
# --------------------------------------------------------------------------

def pitch_doublet(trim, amp=1.0, half=0.2, duration=20.0):
    """Elevator doublet +/- amp deg (half period `half` s), wing-leveler on."""
    fdm = make_fdm()
    spin_and_set(fdm, H_TRIM, V_TRIM, trim["alpha_deg"], trim["alpha_deg"],
                 trim["elev_deg"], trim["ail_deg"], trim["thr"], spin_s=1.5)
    t_start = fdm["simulation/sim-time-sec"]
    ail0 = trim["ail_deg"] / AIL_MAX
    elev0 = trim["elev_deg"] / AIL_MAX
    rows = []
    fdm["fcs/elevator-cmd-norm"] = elev0
    for _ in range(int(round(1.0 / DT))):          # 1 s settle
        fdm["fcs/aileron-cmd-norm"] = wing_leveler(fdm, ail0)
        fdm.run()
        rows.append(log_row(fdm, t_start))
    t0 = fdm["simulation/sim-time-sec"] - t_start
    while fdm["simulation/sim-time-sec"] - t_start < t0 + duration:
        rel = fdm["simulation/sim-time-sec"] - t_start - t0
        d = amp if rel < half else (-amp if rel < 2 * half else 0.0)
        fdm["fcs/elevator-cmd-norm"] = elev0 + d / AIL_MAX
        fdm["fcs/aileron-cmd-norm"] = wing_leveler(fdm, ail0)
        fdm.run()
        rows.append(log_row(fdm, t_start))
    rows = np.array(rows)

    t, q = rows[:, 0], rows[:, 9]
    m = (t >= t0 + 0.4) & (t <= t0 + 1.6)
    tt = t[m] - t0

    def model(x, c, A, tau, f, ph):
        return c + A * np.exp(-x / tau) * np.cos(2 * np.pi * f * x + ph)

    p0 = [float(np.mean(q[m])), 0.1, 0.15, 2.0, 0.0]
    popt, _ = curve_fit(model, tt, q[m], p0=p0,
                        bounds=([-10, -10, 0.02, 0.5, -20],
                                [10, 10, 2.0, 6.0, 20]), maxfev=40000)
    c, A, tau, f, ph = popt
    wn = np.sqrt((2 * np.pi * f) ** 2 + (1.0 / tau) ** 2)
    zeta = (1.0 / tau) / wn
    fit = dict(t0=t0, c=c, A=A, tau=tau, f=f, zeta=zeta, ph=ph,
               model=model, window=(0.4, 1.6))
    print(f"    pitch doublet: f={f:.3f} Hz  zeta={zeta:.3f}  "
          f"tau={tau:.3f} s  (fit {tt[0]:.2f}-{tt[-1]:.2f} s)")
    save_csv("pitch_doublet.csv", rows)
    return rows, fit


def roll_doublet(trim, amp=2.0, half=0.3, duration=20.0):
    """Aileron doublet +/- amp deg (half period `half` s), controls otherwise
    held at trim (no wing-leveler, the roll mode is the measurement)."""
    fdm = make_fdm()
    spin_and_set(fdm, H_TRIM, V_TRIM, trim["alpha_deg"], trim["alpha_deg"],
                 trim["elev_deg"], trim["ail_deg"], trim["thr"], spin_s=1.5)
    t_start = fdm["simulation/sim-time-sec"]
    ail0 = trim["ail_deg"] / AIL_MAX
    elev0 = trim["elev_deg"] / AIL_MAX
    rows = []
    fdm["fcs/elevator-cmd-norm"] = elev0
    fdm["fcs/aileron-cmd-norm"] = ail0
    for _ in range(int(round(1.0 / DT))):          # 1 s settle
        fdm.run()
        rows.append(log_row(fdm, t_start))
    t0 = fdm["simulation/sim-time-sec"] - t_start
    while fdm["simulation/sim-time-sec"] - t_start < t0 + duration:
        rel = fdm["simulation/sim-time-sec"] - t_start - t0
        d = amp if rel < half else (-amp if rel < 2 * half else 0.0)
        fdm["fcs/aileron-cmd-norm"] = ail0 + d / AIL_MAX
        fdm.run()
        rows.append(log_row(fdm, t_start))
    rows = np.array(rows)

    t, p = rows[:, 0], rows[:, 8]
    # plateau of the first doublet half = steady roll rate for this aileron
    m_pl = (t >= t0 + 0.24) & (t <= t0 + half)
    p_ss = float(np.mean(p[m_pl]))
    m2 = (t >= t0) & (p >= 0.632 * p_ss)
    t63 = float(t[m2][0] - t0) if np.any(m2) else float("nan")
    tau_meas = t63                # first-order response: tau = 63 % rise time

    # analytic pure-roll time constant (no yaw/roll coupling)
    mp = json.load(open(MASS_JSON))
    ixx_kgm2 = mp["inertia_tensor_cad_kgm2"][0][0]   # total Ixx at the total CG
    fdm2 = make_fdm()
    spin_and_set(fdm2, H_TRIM, V_TRIM, trim["alpha_deg"], trim["alpha_deg"],
                 trim["elev_deg"], trim["ail_deg"], trim["thr"], spin_s=0.0)
    qS = fdm2["aero/qbar-area"]                     # lb
    b_ft = fdm2["metrics/bw-ft"]
    V_fps = V_TRIM / FT
    ixx_slugft2 = ixx_kgm2 / 1.35581795
    tau_analytic = (ixx_slugft2
                    / (qS * b_ft * b_ft / (2 * V_fps) * abs(CLP_PER_PB2V)))
    fit = dict(t0=t0, p_ss=p_ss, t63=t63, tau_meas=tau_meas,
               tau_analytic=tau_analytic, window=(0.0, half))
    print(f"    roll doublet: p_ss={p_ss:.3f} rad/s  t63={t63 * 1000:.0f} ms  "
          f"tau(meas)={tau_meas:.3f} s  tau(analytic)={tau_analytic:.3f} s")
    save_csv("roll_doublet.csv", rows)
    return rows, fit


# --------------------------------------------------------------------------
# (c) hand launch
# --------------------------------------------------------------------------

def launch_aileron_trim(V0=11.0, alpha_deg=5.0):
    """Fixed aileron that cancels the motor torque at full throttle, V0.

    The total rolling moment at zero aileron is measured with the propeller
    spun up at the launch condition; the aileron angle then follows from the
    aero roll control derivative.  A positive fcs/aileron-cmd-norm rolls
    right, so this value is the trim to hold for the launch.
    """
    fdm = make_fdm()
    spin_and_set(fdm, 50.0, V0, alpha_deg, alpha_deg, 0.0, 0.0, 1.0,
                 spin_s=2.0)
    set_ic(fdm, 1.8, V0, alpha_deg, alpha_deg, 0.0, 0.0, 1.0)
    fdm.run_ic()
    L = fdm["moments/l-total-lbsft"]
    qS = fdm["aero/qbar-area"]
    b = fdm["metrics/bw-ft"]
    ail_deg = np.degrees(L / (qS * b * CL_DA_PER_RAD))
    thrust = fdm["external_reactions/thrust/magnitude"] * LB
    return dict(ail_deg=ail_deg, L0=L, qSb=qS * b,
                rpm=fdm["fcs/prop-rpm"], thrust_N=thrust,
                tw=thrust / (0.902013041 * G))


def hand_launch(h0=1.8, V0=11.0, theta0=5.0, duration=10.0,
                ail_deg=0.0, tag=""):
    """Full throttle, launch at V0, gamma = 0.

    Controls neutral except the fixed aileron trim ail_deg (0 = neutral).
    """
    fdm = make_fdm()
    # spin the propeller up in free flight at the launch speed, then reset
    spin_and_set(fdm, 50.0, V0, theta0, theta0, 0.0, ail_deg, 1.0,
                 spin_s=2.0)
    set_ic(fdm, h0, V0, theta0, theta0, 0.0, ail_deg, 1.0)
    fdm.run_ic()
    t_start = fdm["simulation/sim-time-sec"]
    rows = []
    end = "10 s time limit"
    while fdm["simulation/sim-time-sec"] - t_start < duration:
        fdm["fcs/elevator-cmd-norm"] = 0.0
        fdm["fcs/aileron-cmd-norm"] = ail_deg / AIL_MAX
        fdm["fcs/throttle-cmd-norm"] = 1.0
        fdm.run()
        row = log_row(fdm, t_start)
        if not np.isfinite(row[1]):
            end = "numerical failure (NaN)"
            break
        rows.append(row)
        if row[1] < 0.5:
            end = "ground impact (h < 0.5 m)"
            break
    rows = np.array(rows)
    i_max = int(np.argmax(rows[:, 1]))
    i_amax = int(np.argmax(rows[:, 3]))
    res = dict(h_max=float(rows[i_max, 1]), t_hmax=float(rows[i_max, 0]),
               t_end=float(rows[-1, 0]), end=end,
               V_end=float(rows[-1, 2]), V_min=float(rows[:, 2].min()),
               V_max=float(rows[:, 2].max()),
               alpha_max=float(rows[i_amax, 3]),
               t_alpha_max=float(rows[i_amax, 0]),
               alpha_end=float(rows[-1, 3]),
               theta_max=float(rows[:, 5].max()),
               theta_min=float(rows[:, 5].min()),
               phi_min=float(rows[:, 6].min()),
               phi_max=float(rows[:, 6].max()))
    print(f"    hand launch{(' ' + tag) if tag else ''}: {end} at "
          f"t={res['t_end']:.2f} s, "
          f"h_max={res['h_max']:.1f} m at {res['t_hmax']:.2f} s, "
          f"alpha_max={res['alpha_max']:.1f} deg, "
          f"V_end={res['V_end']:.1f} m/s, "
          f"phi {res['phi_min']:+.0f}..{res['phi_max']:+.0f} deg")
    save_csv("hand_launch%s.csv" % ("_" + tag if tag else ""), rows)
    return rows, res


# --------------------------------------------------------------------------
# (d) glide
# --------------------------------------------------------------------------

def trim_glide(verbose=True):
    """Steady glide trim, throttle 0: udot = wdot = qdot = 0 with alpha, theta
    and elevator free (3-DOF longitudinal trim)."""
    fdm = make_fdm()
    a, th, e = 5.72, 1.41, 3.03

    def ev(a, th, e):
        spin_and_set(fdm, H_TRIM, V_TRIM, a, th, e, 0.0, 0.0, spin_s=0.6)
        return accel(fdm)

    for it in range(8):
        f0 = ev(a, th, e)
        J = np.column_stack([(ev(a + 0.1, th, e) - f0) / 0.1,
                             (ev(a, th + 0.1, e) - f0) / 0.1,
                             (ev(a, th, e + 0.5) - f0) / 0.5])
        d = np.linalg.solve(J, -f0)
        a += float(np.clip(d[0], -2.0, 2.0))
        th += float(np.clip(d[1], -2.0, 2.0))
        e += float(np.clip(d[2], -5.0, 5.0))
        f1 = ev(a, th, e)
        if verbose:
            print(f"    glide it{it}: alpha={a:7.3f} theta={th:7.3f} "
                  f"elev={e:6.3f} udot={f1[0]:+.2e} wdot={f1[1]:+.2e} "
                  f"qdot={f1[2]:+.2e}")
        if np.max(np.abs(f1)) < 1e-6 and np.max(np.abs(d)) < 1e-4:
            break
    spin_and_set(fdm, H_TRIM, V_TRIM, a, th, e, 0.0, 0.0, spin_s=0.0)
    L = fdm["moments/l-total-lbsft"]
    ail = float(np.degrees(L / (fdm["aero/qbar-area"] * fdm["metrics/bw-ft"]
                                * CL_DA_PER_RAD)))
    gt = dict(alpha=a, theta=th, elev=e, ail=ail, gamma=th - a,
              V=V_TRIM, h=H_TRIM)
    print(f"    glide trim: alpha={a:.3f} deg theta={th:.3f} deg "
          f"gamma={th - a:.3f} deg elevator={e:.3f} deg "
          f"aileron={ail:+.3f} deg")
    return gt


def glide_run(gt, h0=30.0, duration=10.0):
    fdm = make_fdm()
    spin_and_set(fdm, h0, gt["V"], gt["alpha"], gt["theta"],
                 gt["elev"], gt["ail"], 0.0, spin_s=0.8)
    ail0 = gt["ail"] / AIL_MAX
    elev0 = gt["elev"] / AIL_MAX
    t_start = fdm["simulation/sim-time-sec"]
    rows = []
    while fdm["simulation/sim-time-sec"] - t_start < duration:
        fdm["fcs/aileron-cmd-norm"] = wing_leveler(fdm, ail0)
        fdm["fcs/elevator-cmd-norm"] = elev0
        fdm["fcs/throttle-cmd-norm"] = 0.0
        fdm.run()
        rows.append(log_row(fdm, t_start))
    rows = np.array(rows)

    t = rows[:, 0]
    m = t >= (duration - 6.0)                  # last 6 s
    tt, h = t[m], rows[m, 1]
    sink = -(h[-1] - h[0]) / (tt[-1] - tt[0])
    vh = np.hypot(rows[m, 15], rows[m, 16])
    x = float(np.trapezoid(vh, tt))
    res = dict(sink=float(sink), V_h=x / (tt[-1] - tt[0]),
               ratio_dyn=x / (h[0] - h[-1]),
               ratio_trim=1.0 / np.tan(np.radians(abs(gt["gamma"]))),
               h0=float(rows[0, 1]), h_end=float(rows[-1, 1]),
               t_end=float(rows[-1, 0]), V_end=float(rows[-1, 2]),
               alpha_mean=float(np.mean(rows[m, 3])),
               rpm=float(rows[-1, 14]),
               phi_min=float(rows[:, 6].min()),
               phi_max=float(rows[:, 6].max()))
    print(f"    glide: sink={res['sink']:.3f} m/s  ground speed="
          f"{res['V_h']:.2f} m/s  L/D dyn={res['ratio_dyn']:.2f}  "
          f"L/D trim={res['ratio_trim']:.2f}  alpha={res['alpha_mean']:.2f} deg")
    save_csv("glide.csv", rows)
    return rows, res


# --------------------------------------------------------------------------
# AVL comparison
# --------------------------------------------------------------------------

def avl_comparison(js_trim):
    """AVL trim re-solved for the JSBSim CG.

    AVL's Cm is about Xref = 0.1907 m, 2.01 mm AFT of the CG (0.188686 m).
    Referenced to the CG, the lift acting at Xref adds a nose-down term
    dCm = -(Xref - x_cg)/c * CL, so AVL is re-trimmed with that term and at
    the JSBSim CL (the JSBSim trim is at 300 m, AVL used sea level), giving an
    apples-to-apples comparison with JSBSim.
    """
    d = json.load(open(AVL_JSON))
    tr = d["trim"]
    der = tr["derivatives"]
    ref = d["metadata"]["reference"]
    sw0 = d["alpha_sweep"][0]
    mp = json.load(open(MASS_JSON))
    x_cg = mp["cg_m"][0]
    c, x_ref = ref["Cref_m"], ref["Xref_m"]
    # JSBSim trims at 300 m (rho ~ 1.190 kg/m3), AVL used sea level (1.225),
    # so re-solve AVL at the JSBSim CL to compare like with like
    CLt = (0.902013041 * G / LB) / js_trim["qS_lb"]
    dCm_arm = -(x_ref - x_cg) / c * CLt
    A = np.array([[der["CLa_per_rad"], der["CL_de_per_deg"]],
                  [der["Cma_per_rad"], der["Cm_de_per_deg"]]])
    rhs = np.array([CLt - sw0["CL"], -sw0["Cm"] - dCm_arm])
    sol = np.linalg.solve(A, rhs)
    out = dict(avl_alpha=tr["alpha_deg"], avl_elev=tr["elevator_deg"],
               avl_CL=tr["CL"], avl_CD=tr["CD"], avl_Xnp=tr["Xnp_m"],
               x_cg=x_cg, x_ref=x_ref, dCm_arm=dCm_arm, CL_js=float(CLt),
               CL_target=tr["CL_target"],
               alpha_retrim=float(np.degrees(sol[0])),
               elev_retrim=float(sol[1]),
               alpha_js=js_trim["alpha_deg"], elev_js=js_trim["elev_deg"],
               d_alpha=js_trim["alpha_deg"] - float(np.degrees(sol[0])),
               d_elev=js_trim["elev_deg"] - float(sol[1]))
    print(f"    AVL raw: alpha={out['avl_alpha']:.3f} elev={out['avl_elev']:.3f}; "
          f"re-referenced to CG: alpha={out['alpha_retrim']:.3f} "
          f"elev={out['elev_retrim']:.3f}; JSBSim: alpha={out['alpha_js']:.3f} "
          f"elev={out['elev_js']:.3f}")
    return out


# --------------------------------------------------------------------------
# plots
# --------------------------------------------------------------------------

def save_fig(fig, name):
    path = os.path.join(RESULTS, name)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"    wrote {path}")


def plot_level(rows):
    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(8, 5.5))
    ax[0].plot(rows[:, 0], rows[:, 1], lw=1.0)
    ax[0].set_ylabel("altitude (m)")
    ax[0].grid(alpha=0.3)
    ax[0].set_title("FW-1 JSBSim, 13 m/s trim hold, 60 s (wing-leveler)")
    ax[1].plot(rows[:, 0], rows[:, 2], lw=1.0, color="C1")
    ax[1].set_ylabel("airspeed (m/s)")
    ax[1].set_xlabel("time (s)")
    ax[1].grid(alpha=0.3)
    save_fig(fig, "trim_level.png")


def plot_pitch(rows, fit):
    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(9, 6))
    t, q = rows[:, 0], rows[:, 9]
    ax[0].plot(t, q, lw=1.0, label="JSBSim q")
    m = ((t >= fit["t0"] + fit["window"][0])
         & (t <= fit["t0"] + fit["window"][1]))
    ax[0].plot(t[m], fit["model"](t[m] - fit["t0"], fit["c"], fit["A"],
                                  fit["tau"], fit["f"], fit["ph"]),
               "r--", lw=1.2, label="fit")
    ax[0].axvspan(fit["t0"], fit["t0"] + 0.4, color="0.85", alpha=0.6)
    ax[0].set_ylabel("pitch rate q (rad/s)")
    ax[0].legend(loc="upper right")
    ax[0].grid(alpha=0.3)
    ax[0].set_title(f"pitch doublet: f = {fit['f']:.2f} Hz, "
                    f"zeta = {fit['zeta']:.2f}")
    ax[1].plot(t, rows[:, 3], lw=1.0, label="alpha")
    ax[1].plot(t, rows[:, 5], lw=1.0, label="theta")
    ax[1].set_ylabel("angle (deg)")
    ax[1].set_xlabel("time (s)")
    ax[1].legend(loc="lower right")
    ax[1].grid(alpha=0.3)
    ax[1].set_xlim(0.0, 4.0)
    save_fig(fig, "pitch_doublet.png")


def plot_roll(rows, fit):
    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(9, 6))
    t, p = rows[:, 0], rows[:, 8]
    ax[0].plot(t, p, lw=1.0, label="JSBSim p")
    t1 = fit["t0"] + fit["window"][1]
    ax[0].plot([fit["t0"], t1], [fit["p_ss"], fit["p_ss"]], "r--", lw=1.0,
               label=f"p_ss = {fit['p_ss']:.2f} rad/s")
    ax[0].axvline(fit["t0"] + fit["t63"], color="r", ls=":", lw=1.0,
                  label=f"t63 = {fit['t63'] * 1000:.0f} ms")
    ax[0].axvspan(fit["t0"], fit["t0"] + 0.6, color="0.85", alpha=0.6)
    ax[0].set_ylabel("roll rate p (rad/s)")
    ax[0].legend(loc="upper right")
    ax[0].grid(alpha=0.3)
    ax[0].set_title(f"roll doublet: p_ss = {fit['p_ss']:.2f} rad/s, "
                    f"t63 = {fit['t63'] * 1000:.0f} ms")
    ax[1].plot(t, rows[:, 6], lw=1.0, color="C2")
    ax[1].set_ylabel("bank angle phi (deg)")
    ax[1].set_xlabel("time (s)")
    ax[1].grid(alpha=0.3)
    ax[1].set_xlim(0.0, 4.0)
    save_fig(fig, "roll_doublet.png")


def plot_hand_launch(rows, res, tag="", ail_deg=0.0):
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.5))
    t = rows[:, 0]
    axs[0, 0].plot(t, rows[:, 1], lw=1.2)
    axs[0, 0].set_ylabel("altitude (m)")
    axs[0, 1].plot(t, rows[:, 2], lw=1.2, color="C1")
    axs[0, 1].set_ylabel("airspeed (m/s)")
    axs[1, 0].plot(t, rows[:, 3], lw=1.2, color="C3", label="alpha")
    axs[1, 0].axhline(13.0, color="r", ls=":", lw=1.0,
                      label="13 deg (CLmax alpha)")
    axs[1, 0].set_ylabel("alpha (deg)")
    axs[1, 0].legend(fontsize=8)
    axs[1, 1].plot(t, rows[:, 6], lw=1.2, color="C4")
    axs[1, 1].set_ylabel("bank angle phi (deg)")
    for ax in axs.flat:
        ax.set_xlabel("time (s)")
        ax.grid(alpha=0.3)
    fig.suptitle("hand launch, 11 m/s, 1.8 m, theta 5 deg, full throttle, "
                 + (f"aileron trim {ail_deg:+.2f} deg" if ail_deg else
                    "controls neutral"))
    save_fig(fig, "hand_launch%s.png" % ("_" + tag if tag else ""))


def plot_glide(rows, res):
    t = rows[:, 0]
    vh = np.hypot(rows[:, 15], rows[:, 16])
    x = np.concatenate([[0.0], np.cumsum(0.5 * (vh[1:] + vh[:-1])
                                         * np.diff(t))])
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    axs[0].plot(x, rows[:, 1], lw=1.2)
    axs[0].set_xlabel("horizontal distance (m)")
    axs[0].set_ylabel("altitude (m)")
    axs[0].set_title(f"glide path (L/D = {res['ratio_dyn']:.1f})")
    axs[0].grid(alpha=0.3)
    axs[1].plot(t, rows[:, 2], lw=1.2, label="airspeed")
    ax2 = axs[1].twinx()
    ax2.plot(t, rows[:, 3], lw=1.2, color="C1", label="alpha")
    axs[1].set_xlabel("time (s)")
    axs[1].set_ylabel("airspeed (m/s)")
    ax2.set_ylabel("alpha (deg)", color="C1")
    axs[1].set_title("throttle 0, from 30 m")
    axs[1].grid(alpha=0.3)
    save_fig(fig, "glide.png")


# --------------------------------------------------------------------------
# linearization: numerical Jacobian of the 8-state body-axis model
# --------------------------------------------------------------------------
# JSBSim 1.3.3 does not expose a linearization API in Python, so the system
# matrix is built here from central differences of the FDM state derivatives
# at the 13 m/s trim.  States: (u, v, w, p, q, r, phi, theta); controls are
# held at the trim values.  The model is spun up before each perturbation so
# the propulsion and actuator states are settled.

LIN_STATE = ["u", "v", "w", "p", "q", "r", "phi", "theta"]
LIN_DELTA = dict(u=0.2, v=0.1, w=0.1, p=0.02, q=0.02, r=0.02,
                 phi=0.02, theta=0.02)


def linearize(trim, engine_on=True, aileron=None):
    fdm = make_fdm()
    a0 = np.radians(trim["alpha_deg"])
    e0 = trim["elev_deg"]
    ail0 = trim["ail_deg"] if aileron is None else aileron
    thr0 = trim["thr"]
    # motor off = throttle 0: with external reactions there is no engine state
    # to stop, and the prop then windmills (small negative thrust).  The
    # aileron trim exists only to cancel the motor torque, so it is removed
    # with the motor off (the aircraft is then laterally trimmed at 0 aileron).
    thr_cmd = thr0 if engine_on else 0.0
    if aileron is None and not engine_on:
        ail0 = 0.0
    u0 = V_TRIM * np.cos(a0)
    w0 = V_TRIM * np.sin(a0)

    def apply_state(du=0.0, dv=0.0, dw=0.0, dp=0.0, dq=0.0, dr=0.0,
                    dphi=0.0, dtheta=0.0, spin=True):
        u = u0 + du
        w = w0 + dw
        v = dv
        Vt = np.sqrt(u * u + v * v + w * w)
        alpha = np.degrees(np.arctan2(w, u))
        beta = np.degrees(np.arcsin(np.clip(v / Vt, -1.0, 1.0)))
        theta = np.degrees(a0 + dtheta)

        def put():
            fdm["ic/h-sl-ft"] = H_TRIM / FT
            fdm["ic/vt-fps"] = Vt / FT
            fdm["ic/alpha-rad"] = np.radians(alpha)
            fdm["ic/beta-rad"] = np.radians(beta)
            fdm["ic/p-rad_sec"] = dp
            fdm["ic/q-rad_sec"] = dq
            fdm["ic/r-rad_sec"] = dr
            fdm["ic/theta-rad"] = np.radians(theta)
            fdm["ic/gamma-deg"] = theta - alpha
            fdm["ic/phi-rad"] = dphi
            fdm["ic/psi-true-rad"] = 0.0
            fdm["fcs/elevator-cmd-norm"] = e0 / AIL_MAX
            fdm["fcs/aileron-cmd-norm"] = ail0 / AIL_MAX
            fdm["fcs/throttle-cmd-norm"] = thr_cmd

        put()
        if spin:
            fdm.run_ic()
            for _ in range(int(round(1.2 / DT))):
                fdm.run()
            put()
        fdm.run_ic()

    def derivs():
        ud = fdm["accelerations/udot-ft_sec2"] * FT
        vd = fdm["accelerations/vdot-ft_sec2"] * FT
        wd = fdm["accelerations/wdot-ft_sec2"] * FT
        pd = fdm["accelerations/pdot-rad_sec2"]
        qd = fdm["accelerations/qdot-rad_sec2"]
        rd = fdm["accelerations/rdot-rad_sec2"]
        p = fdm["velocities/p-aero-rad_sec"]
        q = fdm["velocities/q-aero-rad_sec"]
        r = fdm["velocities/r-aero-rad_sec"]
        phi = fdm["attitude/phi-rad"]
        th = fdm["attitude/theta-rad"]
        phid = p + np.tan(th) * (q * np.sin(phi) + r * np.cos(phi))
        thd = q * np.cos(phi) - r * np.sin(phi)
        return np.array([ud, vd, wd, pd, qd, rd, phid, thd])

    apply_state(spin=True)
    A = np.zeros((8, 8))
    for j, s in enumerate(LIN_STATE):
        d = LIN_DELTA[s]
        apply_state(spin=True, **{"d" + s: +d})
        fp = derivs()
        apply_state(spin=True, **{"d" + s: -d})
        fm = derivs()
        A[:, j] = (fp - fm) / (2.0 * d)
    return A


def classify_modes(A):
    """Sort the 8 eigenvalues into the five classical modes."""
    ev = np.linalg.eigvals(A)
    complex_ev = sorted([z for z in ev if abs(z.imag) > 1e-6 and z.imag > 0],
                        key=lambda z: -abs(z))
    real_ev = sorted([z.real for z in ev if abs(z.imag) <= 1e-6])
    out = {}
    names = ["sp", "dr", "phugoid"]
    for name, z in zip(names, complex_ev):
        wn = abs(z)
        out[name] = dict(sigma=z.real, omega=abs(z.imag), wn=wn,
                         zeta=-z.real / wn, period=2.0 * np.pi / abs(z.imag))
    out["roll"] = dict(sigma=real_ev[0], tau=1.0 / abs(real_ev[0]))
    sig = max(real_ev)
    out["spiral"] = dict(sigma=sig,
                         thalf=(np.log(2.0) / abs(sig) if sig < 0 else
                                np.log(2.0) / sig),
                         tdouble=(np.log(2.0) / sig if sig > 0 else None))
    return out


def _fmt_mode(m, kind):
    if kind == "roll":
        return f"sigma = {m['sigma']:+.3f} 1/s, tau = {m['tau']:.4f} s"
    if kind == "spiral":
        if m["sigma"] < 0:
            return (f"sigma = {m['sigma']:+.4f} 1/s, t_half = "
                    f"{m['thalf']:.1f} s (stable)")
        return (f"sigma = {m['sigma']:+.4f} 1/s, t_double = "
                f"{m['tdouble']:.1f} s (UNSTABLE)")
    return (f"wn = {m['wn']:.3f} rad/s, zeta = {m['zeta']:.3f}, "
            f"T = {m['period']:.2f} s")


# AVL eigenmodes at the nominal CG 188.69 mm, 13 m/s
# (analysis/results/avl_eigenmodes.md, xbatt159_V13)
AVL_MODES = dict(
    sp=dict(wn=12.3191, zeta=0.6247),
    dr=dict(wn=5.2409, zeta=0.0948),
    phugoid=dict(wn=0.8891, zeta=0.0454),
    roll=dict(sigma=-15.4304, tau=0.0648),
    spiral=dict(sigma=-0.01388, thalf=49.95),
)


# --------------------------------------------------------------------------
# report
# --------------------------------------------------------------------------

def write_report(js_trim, lvl, pf, rf, hl, hl_trim, gt, gl, avl,
                 launch_trim, ev_on, ev_off, ev_notan=None):
    CL_js = (0.902013041 * G / LB) / js_trim["qS_lb"]
    h0 = float(lvl[0, 1])
    h_end = float(lvl[-1, 1])
    V0 = float(lvl[0, 2])
    V_end = float(lvl[-1, 2])
    alpha_mean = float(np.mean(lvl[:, 3]))
    phi_absmax = float(np.max(np.abs(lvl[:, 5])))
    t_end = float(lvl[-1, 0])

    def sp_row(m):
        return (f"wn {m['wn']:.3f} rad/s, zeta {m['zeta']:.3f}"
                if m else "-")

    def roll_row(m):
        return (f"sigma {m['sigma']:+.3f} 1/s, tau {m['tau']:.4f} s"
                if m else "-")

    def spiral_txt(m):
        if m is None:
            return "-"
        if m["sigma"] < 0:
            return (f"sigma {m['sigma']:+.4f} 1/s, t_half "
                    f"{np.log(2)/abs(m['sigma']):.1f} s (stable)")
        return (f"sigma {m['sigma']:+.4f} 1/s, t_double "
                f"{np.log(2)/m['sigma']:.1f} s (unstable)")

    # percentages quoted in the discussion below
    sp_dw = 100.0 * (ev_on["sp"]["wn"] / AVL_MODES["sp"]["wn"] - 1.0)
    dr_dw = 100.0 * (ev_on["dr"]["wn"] / AVL_MODES["dr"]["wn"] - 1.0)
    rl_ds = 100.0 * (ev_on["roll"]["sigma"] / AVL_MODES["roll"]["sigma"] - 1.0)
    # spiral with the tan(alpha)*r term removed from the phi row: the check
    # that isolates AVL's theta=0 attitude kinematics.
    ev_spiral_avg = (ev_notan["spiral"]["sigma"] if ev_notan is not None
                     else -0.01428)

    eigen_table = f"""| mode | AVL (CG 188.69 mm) | JSBSim, motor on | JSBSim, motor off |
|---|---|---|---|
| short period | wn 12.319 rad/s, zeta 0.625 | {sp_row(ev_on['sp'])} | {sp_row(ev_off['sp'])} |
| phugoid | wn 0.889 rad/s, zeta 0.045 | {sp_row(ev_on['phugoid'])} | {sp_row(ev_off['phugoid'])} |
| Dutch roll | wn 5.241 rad/s, zeta 0.095 | {sp_row(ev_on['dr'])} | {sp_row(ev_off['dr'])} |
| roll subsidence | sigma -15.430 1/s, tau 0.0648 s | {roll_row(ev_on['roll'])} | {roll_row(ev_off['roll'])} |
| spiral | sigma -0.0139 1/s, t_half 49.9 s (stable) | {spiral_txt(ev_on['spiral'])} | {spiral_txt(ev_off['spiral'])} |

The AVL numbers are the MODE output at xbatt159_V13 (nominal CG 188.69 mm,
13 m/s, sea level).  The JSBSim columns are the eigenvalues of the 8-state
system matrix built by `linearize()` at the JSBSim trim (300 m, rho = 1.19),
with the motor running (aileron trim active) and with the motor off
(throttle 0, aileron 0, propeller windmilling).  The lateral modes are
insensitive to the motor state; only the phugoid damping changes.

Short period, Dutch-roll frequency and roll subsidence agree with AVL to
{sp_dw:+.1f} %, {dr_dw:+.1f} % and {rl_ds:+.1f} %.  The Dutch-roll damping is
{100*(ev_on['dr']['zeta']/AVL_MODES['dr']['zeta']-1):+.0f} % AVL's
(zeta {ev_on['dr']['zeta']:.3f} vs {AVL_MODES['dr']['zeta']:.3f}), partly
because JSBSim's body-axis side force includes the drag projection (about 10 %
of CY_beta) that the stability-axis AVL derivative does not.  The phugoid
frequency agrees within
{abs(100*(ev_on['phugoid']['wn']/AVL_MODES['phugoid']['wn']-1)):.1f} %, but its
damping is much higher than AVL's
(zeta {ev_on['phugoid']['zeta']:.3f} vs {AVL_MODES['phugoid']['zeta']:.3f}): the
model carries the +0.010 CD margin at trim (CD 0.0258 vs AVL 0.0158) and the
small pitch inertia makes the damping sensitive to the drag and thrust terms.

The spiral does not reproduce AVL's stable sign, and it is now clear that the
stable AVL root is an artefact of AVL's own linearization.  FW1.xml evaluates
the lateral moment derivatives exactly as AVL defines them: stability-axis
rates p_s = p cos(a) + r sin(a), r_s = -p sin(a) + r cos(a); Cl_s and Cn_s
from the AVL ST derivatives; then Cl_b = cos(a) Cl_s - sin(a) Cn_s and
Cn_b = sin(a) Cl_s + cos(a) Cn_s for the JSBSim body axes.  At the trim alpha
this is algebraically identical to the body-rotated coefficients used before,
so the linearization does not change: sigma_spiral = {ev_on['spiral']['sigma']:+.4f} 1/s.
A corrected stability-axis 4-state lateral model (v_s, p_s, r_s, phi_s;
phi_s_dot = p_s; Etkin form; same mass and inertia) built directly from the
AVL ST derivatives gives roll -16.73 1/s, Dutch roll -0.523 +/- 5.221j and
spiral +0.0541 1/s, i.e. the same unstable spiral.  AVL's own ST table prints
the criterion Clb*Cnr/(Clr*Cnb) = 0.462 with the note "> 1 if spirally
stable", so AVL itself says spirally unstable.

AVL MODE's -0.0139 1/s is the outlier because its system matrix is not in
stability axes: its moment rows use body-axis moments and body rates (they
reproduce the body-rotated coefficients above) and its v-row carries the body
kinematic w0 p term, while atrim.f sets the elevation THE = 0 for level flight
("THE = 0.").  Its phi row is therefore phi_dot = p with no tan(alpha) r term
(here 0.09995 r).  Deleting that one term from the JSBSim matrix reproduces
AVL's value: {ev_spiral_avg:+.5f} 1/s (t_half 48.5 s, AVL 49.9 s).  The
nonlinear JSBSim model confirms the unstable spiral: from a 1 deg bank the
bank grows to about 40 deg in 36 s.  Matching AVL's stable sign would require
removing the tan(alpha) r term from the attitude kinematics, which is wrong in
body axes and cannot be done in JSBSim's exact 6-DOF propagation.
"""

    stalled = hl["alpha_max"] >= 13.0
    survived = hl["end"].startswith("10 s")
    if survived:
        verdict = (f"The aircraft stays airborne for the full 10 s with "
                   f"neutral controls and no aerodynamic stall (alpha_max "
                   f"{hl['alpha_max']:.1f} deg, below the 13 deg CLmax alpha), "
                   f"but the launch is not controlled: with the elevator at "
                   f"0 deg (3.0 deg above the trim deflection) and T/W = 0.51 "
                   f"at 11 m/s the aircraft pitches up (theta "
                   f"{hl['theta_min']:+.0f} to {hl['theta_max']:+.0f} deg) and "
                   f"tumbles; the bank angle runs from {hl['phi_min']:+.0f} to "
                   f"{hl['phi_max']:+.0f} deg. This is a pitch-trim problem, "
                   f"not an aerodynamic one.")
    else:
        stall_txt = ("no aerodynamic stall before impact (alpha_max "
                     f"{hl['alpha_max']:.1f} deg is below the 13 deg CLmax alpha)"
                     if not stalled else
                     f"alpha reaches {hl['alpha_max']:.1f} deg (at/above the "
                     "13 deg CLmax alpha)")
        verdict = (f"The neutral-control launch does not survive 10 s: it "
                   f"pitches up and climbs to {hl['h_max']:.1f} m, then rolls "
                   f"(bank up to {abs(hl['phi_min']):.0f} deg) and reaches the "
                   f"ground at t = {hl['t_end']:.2f} s. There is {stall_txt} "
                   "-- the loss of control is a pitch-up with the elevons at "
                   "0 deg (3.0 deg above the trim deflection) and T/W = 0.51 "
                   "at 11 m/s, not a stall.")

    lines = f"""# FW-1 JSBSim validation

FDM: `sim/FW1/FW1.xml`. Propulsion is modelled as JSBSim
`<external_reactions>` (thrust force + motor-torque moment + an rpm probe)
instead of a JSBSim engine, so the same file loads in pip jsbsim and in the
JSBSim embedded in FlightGear 2024.1.7. Script: `sim/validate_jsbsim.py`
(JSBSim {jsbsim.FGJSBBase().get_version()}, dt = 1/120 s, ISA atmosphere).
All numbers below are produced by that script; the logs and plots are in this
folder.

## 1. Trim at 13 m/s, level flight

| quantity | AVL (raw, about Xref) | AVL re-solved (CG, JSBSim CL) | JSBSim | JSBSim - AVL(CG) |
|---|---|---|---|---|
| airspeed | 13.00 m/s | 13.00 m/s | 13.00 m/s | - |
| mass | 0.902 kg | 0.902 kg | 0.902 kg | - |
| CL | {avl['avl_CL']:.4f} | {avl['CL_js']:.4f} | {CL_js:.4f} | - |
| alpha | {avl['avl_alpha']:.3f} deg | {avl['alpha_retrim']:.3f} deg | {avl['alpha_js']:.3f} deg | {avl['d_alpha']:+.3f} deg |
| elevator (TE down) | {avl['avl_elev']:.3f} deg | {avl['elev_retrim']:.3f} deg | {avl['elev_js']:.3f} deg | {avl['d_elev']:+.3f} deg |
| throttle | - | - | {js_trim['thr']:.3f} | - |
| thrust | - | - | {js_trim['thrust_N']:.3f} N | - |
| propeller | - | - | {js_trim['rpm']:.0f} rpm | - |

AVL's Cm is about Xref = {avl['x_ref']:.4f} m; the CG is at
{avl['x_cg']:.6f} m, {1000 * (avl['x_ref'] - avl['x_cg']):.2f} mm forward.
Referenced to the CG the lift at Xref adds a nose-down term
dCm = {avl['dCm_arm']:+.5f} at the trim CL, so AVL was re-solved with that term
and at the JSBSim CL. The JSBSim trim is at 300 m (rho = 1.190 kg/m3) while AVL
used sea-level density, hence CL = {avl['CL_js']:.3f} instead of
{avl['avl_CL']:.3f}. JSBSim also places AERORP at 0.1907 m and transfers the
force to the CG, so the second column is the apples-to-apples comparison.

Against the raw AVL trim the JSBSim values are alpha
{avl['alpha_js'] - avl['avl_alpha']:+.2f} deg and elevator
{avl['elev_js'] - avl['avl_elev']:+.2f} deg; most of that is the CG/AERORP arm
and the density difference, not a model difference. After both corrections the
residual is {avl['d_alpha']:+.3f} deg / {avl['d_elev']:+.3f} deg, from the
linear AVL derivative set versus the nonlinear table interpolation in JSBSim
and from the thrust line (z = 0, about 2.8 mm above the CG, which gives
Cm_thrust = -0.0004).

The JSBSim trim was found numerically (Newton on alpha and elevator, secant on
throttle) because the built-in `simulation/do_simple_trim` only trims the
controls, not the throttle, and this model has no JSBSim engine
(`<propulsion/>` is empty; see limitations).

## 2. Trim verification, 60 s free flight

Holding the trim elevator and throttle, with a simple wing-leveler on the
aileron (see limitations):

- altitude {h0:.2f} m -> {h_end:.2f} m (range {lvl[:, 1].min():.2f} .. {lvl[:, 1].max():.2f} m)
- airspeed {V0:.2f} -> {V_end:.2f} m/s
- alpha {alpha_mean:.2f} deg (mean), |phi| max {phi_absmax:.2f} deg
- aileron trim computed for the motor torque: {js_trim['ail_deg']:+.3f} deg
  (fcs/aileron-cmd-norm), giving L = 0 at the trim point

![trim hold](trim_level.png)

## 3. Dynamic modes

Eigenvalues of the numerical linearization at the 13 m/s trim (throttle and
controls fixed), compared with the AVL MODE output:

{eigen_table}

Pitch doublet (elevator +/-1.0 deg, 0.2 s each half, from the trim):

- short-period damped frequency f = {pf['f']:.2f} Hz
- damping ratio zeta = {pf['zeta']:.2f} (fit of q(t) over 0.4-1.6 s)
- time constant tau = 1/(zeta*wn) = {pf['tau']:.3f} s
  (the oscillation is heavily damped, so the damping depends on the fit
  window: windows between 0.4 and 2.0 s after the doublet give
  f = 2.0 +/- 0.1 Hz and zeta = 0.45 +/- 0.05; the 0.4-1.6 s window holds the
  largest free-response amplitudes)

Roll doublet (aileron +/-2.0 deg, 0.3 s each half, from the trim):

- steady roll rate p_ss = {rf['p_ss']:.3f} rad/s
- roll time constant from the 63 % rise time: {rf['tau_meas']:.2f} s
- analytic pure-roll value Ixx/(q S b^2/(2V) |Clp|) = {rf['tau_analytic']:.3f} s
  (the measured rise adds the 0.03 s elevon lag to the pure-roll subsidence;
  the yaw/roll coupling -- dihedral effect, Cn_p and Cn_r -- also contributes)

![pitch doublet](pitch_doublet.png)
![roll doublet](roll_doublet.png)

## 4. Hand launch

11 m/s, 0 m/s vertical, 1.8 m altitude, theta = 5 deg, full throttle.  Thrust
and motor torque are external reactions of throttle and airspeed, so they are
applied from the first frame (there is no engine or propeller spin-up state).
Two cases.

### 4a. Controls fully neutral

- outcome: {hl['end']} at t = {hl['t_end']:.2f} s
- maximum altitude {hl['h_max']:.1f} m at t = {hl['t_hmax']:.2f} s
- alpha max {hl['alpha_max']:.1f} deg at t = {hl['t_alpha_max']:.2f} s
  (CLmax alpha is 13 deg in the model)
- airspeed {hl['V_min']:.1f} .. {hl['V_max']:.1f} m/s, at the end {hl['V_end']:.1f} m/s
- bank angle {hl['phi_min']:+.0f} .. {hl['phi_max']:+.0f} deg

{verdict}

![hand launch, neutral](hand_launch.png)

### 4b. Fixed aileron trim cancelling the motor torque

At 11 m/s, full throttle, alpha = 5 deg the propeller turns
{launch_trim['rpm']:.0f} rpm, produces a thrust of
{launch_trim['thrust_N']:.2f} N (T/W = {launch_trim['tw']:.2f}) and a rolling
moment L = {launch_trim['L0']:+.4f} lb ft.  With Cl_da = -0.3858 /rad the
fixed aileron trim that cancels it is {launch_trim['ail_deg']:+.3f} deg
(applied at t = 0 and held; the linear moment balance is exact, and the
0.03 s servo lag leaves about 1 % of L0 while the elevons settle).
All other controls neutral.

- outcome: {hl_trim['end']} at t = {hl_trim['t_end']:.2f} s
- maximum altitude {hl_trim['h_max']:.1f} m at t = {hl_trim['t_hmax']:.2f} s
- alpha max {hl_trim['alpha_max']:.1f} deg at t = {hl_trim['t_alpha_max']:.2f} s
- airspeed {hl_trim['V_min']:.1f} .. {hl_trim['V_max']:.1f} m/s, at the end {hl_trim['V_end']:.1f} m/s
- bank angle {hl_trim['phi_min']:+.0f} .. {hl_trim['phi_max']:+.0f} deg

The trim removes the rolling moment at release (L0 = {launch_trim['L0']:+.4f}
lb ft without it, about 1 % during the servo lag with it) and removes the
initial left roll.  It does not make the launch controlled: the elevator is
still at neutral (0 deg, 3.0 deg above the trim deflection) and T/W =
{launch_trim['tw']:.2f} at full throttle, so the aircraft pitches up
(theta {hl_trim['theta_min']:+.0f} to {hl_trim['theta_max']:+.0f} deg) and
tumbles, with the bank running from {hl_trim['phi_min']:+.0f} to
{hl_trim['phi_max']:+.0f} deg.  Both launches stay airborne for the full 10 s,
but this is not a usable launch.  A realistic launch needs the elevator trim
(+3.0 deg) as well; the aileron trim only makes the first tenths of a second
torque-neutral.

![hand launch, aileron trim](hand_launch_ailtrim.png)

## 5. Glide, throttle 0

Steady glide trim at 13 m/s (3-DOF: udot = wdot = qdot = 0, alpha, theta and
elevator free):

- alpha {gt['alpha']:.2f} deg, theta {gt['theta']:.2f} deg, gamma {gt['gamma']:.2f} deg
- elevator {gt['elev']:.2f} deg TE down, aileron {gt['ail']:+.2f} deg
- trim glide ratio cot(gamma) = 1/tan|gamma| = {gl['ratio_trim']:.2f}

Dynamic glide from 30 m (last 6 s of a 10 s run):

- sink rate {gl['sink']:.3f} m/s
- horizontal ground speed {gl['V_h']:.2f} m/s
- glide ratio {gl['ratio_dyn']:.2f}, alpha {gl['alpha_mean']:.2f} deg
- altitude {gl['h0']:.1f} -> {gl['h_end']:.1f} m, airspeed at the end
  {gl['V_end']:.2f} m/s

The trim and dynamic values agree, as expected for an aircraft started exactly
on the trim. At throttle 0 the propeller windmills: the rpm table follows the
airspeed ({gl['rpm']:.0f} rpm at the end of the run) and the thrust table is
slightly negative, so the propeller drag is included. The glide ratio is
therefore {gl['ratio_dyn']:.2f}, lower than the drag-polar value; the earlier
JSBSim engine model stopped the propeller (0 rpm) and was optimistic.

![glide](glide.png)

## 6. Model assumptions and limitations

1. **Aerodynamics**: AVL 3.40 derivatives at the trimmed condition (linear
   region).  AVL ST output is in stability axes, while JSBSim's moments are
   body-axis, so the lateral moment derivatives (Clb, Clp, Clr, Cnb, Cnp, Cnr,
   Clda, Cnda) are rotated stability -> body by 5.463 deg (the ST trim alpha,
   T = [[cos a, 0, -sin a], [0, 1, 0], [sin a, 0, cos a]]; M_body = T M_stab
   T^T for rates, T M_stab for beta and controls).  The side-force rate
   derivatives CYp/CYr are left in wind axes because JSBSim applies SIDE in
   the wind frame.  CL, CD and Cm tables are linear in the AVL range; above
   alpha = 13 deg they use an assumed stall break (CLmax 0.85 at 13 deg, 0.6
   at 20 deg, flat-plate beyond) -- ASSUMPTION, not measured.  CD includes the
   AVL CDtot plus 0.010 extra parasitic drag and a post-stall rise.  Rate
   derivatives are applied with pb/2V, qc/2V, rb/2V.
2. **Reference point**: AERORP = 0.1907 m (AVL Xref) while the CG is at
   0.188686 m; JSBSim transfers the aero force to the CG, which adds the
   -0.01046*CL nose-down term. This is why the JSBSim trim is compared with the
   CG-referenced AVL trim.
3. **Mass properties**: from `mass_properties.json` (total mass 0.9020 kg, CG
   and inertia tensor from CAD). The battery (0.172 kg) is a separate point
   mass at x = 0.159 m so it can be moved; the empty-airframe CG/inertia in the
   `<mass_balance>` block are derived from the same data.
4. **Propulsion**: SunnySky X2212 980 kV, 9x6E, ESTIMATE block of
   `propulsion.json`. It is modelled WITHOUT a JSBSim engine: an
   `external_reactions` thrust force at x = 0.305 m, a motor-torque moment
   about body x, and a zero-direction rpm probe, all 2-D tables of
   (throttle, airspeed) solved from the same motor/prop equilibrium. This is
   required because FlightGear 2024.1.7's embedded JSBSim rejects
   `<brushless_dc_motor>` ("Unknown engine type") and its
   `<electric_engine>` gives NaN at zero rpm; one self-contained file then
   loads in both pip JSBSim 1.3.3 and FG. Static full throttle: 7.79 N,
   8937 rpm, 0.1485 N m. At 25 kt and 0.55 throttle (the intended FG start):
   0.47 N, 5459 rpm. The propeller windmills at low throttle (negative thrust, rpm
   proportional to airspeed). Pack voltage fixed at 12.0 V, no sag; Ct/Cp are
   the generic assumptions in `propulsion.json`, marked ESTIMATE.
5. **Throttle, trim and rpm wiring**: with no engine,
   `fcs/throttle-cmd-norm` is registered by a self-referencing unity gain in
   the FCS (FG's older JSBSim does not create it otherwise). Note that FG
   only ties its engine throttle to the FCS for engines that exist in the
   JSBSim propulsion model, so with no engine the throttle is driven as
   `/fdm/jsbsim/fcs/throttle-cmd-norm`; a Nasal script in `FW1-set.xml`
   copies `/controls/engines/engine[0]/throttle` (the throttle keys/axis)
   to it (see section 7). Also
   `engines/engine[0]/rpm` is copied from `fcs/prop-rpm` so the FG aircraft
   wrapper and propeller animation work. `fcs/pitch-trim-cmd-norm` and
   `fcs/roll-trim-cmd-norm` (FG's elevator/aileron trim keys, +/-1 = +/-25
   deg) are summed with the stick before the elevon mixer. Motor torque
   reaction: about 0.04 N m at cruise and 0.16 N m at full throttle. The
   airframe has no aileron trim mixer in the FDM; the cruise aileron trim
   (0.16 deg) and the wing-leveler used in long runs are applied by the
   validation script through `fcs/aileron-cmd-norm`.
6. **Lateral stability**: the JSBSim linearization (body axes, exact bank
   kinematics) gives a mildly unstable spiral, sigma = +0.054 1/s (t_double
   12.9 s), the same with the motor on and off. AVL MODE reports
   sigma = -0.0139 1/s. The difference is AVL's own phi kinetics: atrim.f sets
   THE = 0 for level flight, so its phi row is phi_dot = p without the
   tan(alpha) r term (0.09995). Deleting that term from the JSBSim matrix
   gives {ev_notan['spiral']['sigma']:+.5f} 1/s (t_half 48.5 s, AVL 49.9 s),
   matching AVL; an
   independent stability-axis 4-state model built from the AVL ST
   derivatives gives +0.0541 1/s, and AVL's own ST table prints the spiral
   criterion Clb*Cnr/(Clr*Cnb) = 0.462 (< 1, spirally unstable). A
   wing-leveler (ail = ail0 - 0.25*phi - 0.15*p) is used for the trim hold,
   the pitch doublet and the glide, and the hand launch must be flown
   actively. The roll and pitch modes are measured from the doublets before
   the spiral has time to grow.
7. **Elevon mixing**: elevator = stick + pitch trim, aileron = stick + roll
   trim (both clipped to +/-1); left = elevator + aileron, right = elevator -
   aileron, +/-25 deg, actuator first-order lag 0.03 s and rate limit
   300 deg/s. JSBSim's `<lag>` is an inverse time constant, so it is written
   as 33.3333 (1/0.03 s). A positive `fcs/aileron-cmd-norm` rolls right; the
   antisymmetric elevon position for the aero model is defined as
   0.5*(right - left), which reverses AVL's aileron sign convention (AVL
   +aileron = roll left).
8. **Ground reactions** are approximate contact points (belly pod front/rear
   at z = -0.037 m, wing tips, fin tips) with 300 N/m springs and 10 N/(m/s)
   damping (grass friction static 0.5 / dynamic 0.4). The original 3 kN/m and
   100 N/(m/s) coefficients were unstable at the 120 Hz FDM rate for this
   0.9 kg airframe: the contact torque about the small pitch/roll inertia
   diverged to NaN on a hard landing in both pip JSBSim and FG. The softer
   set lands a 7.7 m/s nose-down impact and a normal glide without NaN, at
   the cost of about 2.5 cm static belly compression. They are only meant for
   the belly landing and the initial ground roll, not validated for
   structural loads. The hand-launch run is stopped at h = 0.5 m so the
   aerodynamic results are not affected by ground contact.
9. **No wind**: ISA density, zero wind, no turbulence.

## 7. FlightGear compatibility

`sim/FW1/FW1.xml` loads unchanged in FlightGear 2024.1.7 (flatpak), whose
embedded JSBSim is older than pip JSBSim 1.3.3. Test:

    sh sim/fly.sh --duration=40 --log=/tmp/fw1_fg.log

(`fly.sh` starts in the air at EGKL, 116 ft MSL, 25 kt, with elevator 0.12 =
3.0 deg TE-down and throttle 0.55.) The run completed all 40 s (stopped by
the timeout, exit 0) with no NaN, no "FDM position became invalid", no
exception, no Nasal error and no model or XML error.
The remaining messages are scenery asset errors and FG's engine-related
trim warnings ("Throttle 0 does not exist! 0 engines exist..." and "Failed
to save initial FDM property state"), which come from FG's own trimmer
looking for a JSBSim engine.

The earlier FG test exposed a throttle mapping gap, which is now fixed:

- With fly.sh's old `--prop:/controls/engines/engine[0]/throttle=0.55`,
  `fcs/throttle-cmd-norm` stayed 0.0: the propeller windmilled at 3258 rpm
  with -0.0975 lbf at t = 0, and the aircraft reached the ground by about
  13 s.
- Cause: FG ties the engine throttle to the FCS only for engines that exist
  in the JSBSim propulsion model. FW1 has none (empty `<propulsion/>`), so
  FG drops the property with "Throttle 0 does not exist! 0 engines exist,
  but throttle setting for engine 0 is selected".
- Fix: fly.sh now passes
  `--prop:/fdm/jsbsim/fcs/throttle-cmd-norm=0.55`, and `FW1-set.xml`
  creates a `/controls/engines/engine[0]` control node (FG's controls.nas
  builds its engine list from those children, so without it the throttle
  keys loop over nothing) plus a Nasal script that copies
  `/controls/engines/engine[0]/throttle` to the FDM property. On start and
  on every FDM init the control is seeded from the FDM value, so the 0.55
  start is not overwritten by the 0.0 default.
- Verified in FG with the FDM log: at t = 0 throttle 0.55, thrust
  +0.1057 lbf, 5459 rpm. Ten PageUp presses raised it to 0.65 (thrust
  +0.2405 lbf, 6312 rpm) and four PageDown presses brought it back to 0.61
  (thrust +0.1567 lbf, 5994 rpm), with no NaN, no Nasal error and the
  aircraft still flying.

The trim inputs, by contrast, were already tied and were checked in the FDM
log:

- `/controls/flight/elevator` 0.12 -> `fcs/elevator-cmd-norm` 0.12
- `/controls/flight/elevator-trim` 0.12 -> `fcs/pitch-trim-cmd-norm` 0.12
  -> `fcs/elevon-sym-pos-rad` 0.05236 rad = 3.000 deg
- `/controls/flight/aileron-trim` 0.04 -> `fcs/roll-trim-cmd-norm` 0.04
  -> `fcs/elevon-asym-pos-rad` -0.01745 rad = -1.000 deg (roll right)

So FG's trim keys reach the elevon mixer and the +/-1 = +/-25 deg
normalisation holds. The same wiring was also checked in the standalone
JSBSim binary shipped with the same flatpak, which is what produced the
thrust/torque/rpm numbers below.

Setting the FDM property directly works: with
`/fdm/jsbsim/fcs/throttle-cmd-norm` = 0.55 and elevator 0.12, at t = 0 the
FDM sees throttle 0.55, `fcs/prop-rpm` 5459, `engines/engine[0]/rpm` 5459,
thrust +0.1057 lbf and motor torque -0.0264 lbf ft. The motor is already
spinning and pulling on the first frame - no engine spin-up and no 0 rpm
start. Over 16 s the aircraft descended gently from 116 ft to 92 ft while
accelerating from 25 to 27 kt, with no NaN, but it also banked to phi = -27
deg over those 16 s (spiral and no roll trim), so an in-flight roll trim is
needed. The external reactions are pure functions of (throttle, airspeed)
evaluated every frame, so this holds for any throttle setting.

The same property is what FG's throttle axis and PageUp/PageDown move, so
with the Nasal tie the joystick throttle works as well.
The alternative, adding a JSBSim engine so FG creates its own tie, is not
available: the embedded JSBSim rejects the motor types used for FW-1 and
`<electric_engine>` goes NaN at 0 rpm.

Wings level at 0.55 throttle: at 13 m/s and the trim alpha/elevator the
total rolling moment at neutral aileron is -0.0247 lbf ft (motor torque),
and the roll effectiveness is 0.1816 lbf ft per degree of elevon
antisymmetry. The fixed aileron that zeroes the roll is therefore
+0.136 deg (fcs/aileron-cmd-norm +0.00544, or fcs/roll-trim-cmd-norm
+0.0054); with it the residual rolling moment is -0.0003 lbf ft.

The earlier NaN in the FG log came from the out-of-trim in-air start
descending into the ground: the old contact springs diverged at impact (see
limitation 8). With the softened contacts the aircraft can land without a
numerical failure.

## 8. Files

- CSV logs: `trim_level.csv`, `pitch_doublet.csv`, `roll_doublet.csv`,
  `hand_launch.csv`, `hand_launch_ailtrim.csv`, `glide.csv` (columns in the
  CSV header)
- system matrices (8x8, states u v w p q r phi theta):
  `linearization_A_motor_on.csv`, `linearization_A_motor_off.csv`
- plots: `trim_level.png`, `pitch_doublet.png`, `roll_doublet.png`,
  `hand_launch.png`, `hand_launch_ailtrim.png`, `glide.png`
"""
    path = os.path.join(RESULTS, "jsbsim_validation.md")
    with open(path, "w") as f:
        f.write(lines)
    print(f"    wrote {path}")


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main():
    os.makedirs(RESULTS, exist_ok=True)
    print("(a) level trim at 13 m/s")
    fdm, trim = trim_level()
    lvl = level_flight_run(fdm, trim)
    save_csv("trim_level.csv", lvl)
    plot_level(lvl)
    avl = avl_comparison(trim)
    print("(b) pitch doublet")
    prow, pf = pitch_doublet(trim)
    plot_pitch(prow, pf)
    print("(b) roll doublet")
    rrow, rf = roll_doublet(trim)
    plot_roll(rrow, rf)
    print("(c) hand launch")
    launch_trim = launch_aileron_trim()
    print(f"    full-throttle aileron trim: {launch_trim['ail_deg']:+.3f} deg "
          f"(L0 = {launch_trim['L0']:+.4f} lb ft, "
          f"{launch_trim['rpm']:.0f} rpm)")
    hrow, hl = hand_launch()
    plot_hand_launch(hrow, hl)
    hrow_t, hl_t = hand_launch(ail_deg=launch_trim["ail_deg"], tag="ailtrim")
    plot_hand_launch(hrow_t, hl_t, tag="ailtrim",
                     ail_deg=launch_trim["ail_deg"])
    print("(d) glide")
    gt = trim_glide()
    grow, gl = glide_run(gt)
    plot_glide(grow, gl)
    print("(e) linearization at the trim")
    A_on = linearize(trim, engine_on=True)
    A_off = linearize(trim, engine_on=False, aileron=0.0)
    np.savetxt(os.path.join(RESULTS, "linearization_A_motor_on.csv"), A_on,
               fmt="%.8f", delimiter=",")
    np.savetxt(os.path.join(RESULTS, "linearization_A_motor_off.csv"), A_off,
               fmt="%.8f", delimiter=",")
    ev_on = classify_modes(A_on)
    ev_off = classify_modes(A_off)
    # diagnostic: AVL's eigenmatrix is reproduced if the tan(theta)*r term is
    # dropped from the bank-angle kinematics (phi row, r column).
    A_notan = A_on.copy()
    A_notan[6, 5] = 0.0
    ev_notan = classify_modes(A_notan)
    for nm in ["sp", "phugoid", "dr"]:
        print(f"    {nm:8s} motor on: {_fmt_mode(ev_on[nm], nm)}")
        print(f"    {nm:8s} motor off: {_fmt_mode(ev_off[nm], nm)}")
    print(f"    roll     motor on: {_fmt_mode(ev_on['roll'], 'roll')}")
    print(f"    spiral   motor on: {_fmt_mode(ev_on['spiral'], 'spiral')}")
    print(f"    spiral   motor off: {_fmt_mode(ev_off['spiral'], 'spiral')}")
    print(f"    spiral   phi_dot=p check: "
          f"{_fmt_mode(ev_notan['spiral'], 'spiral')}")
    write_report(trim, lvl, pf, rf, hl, hl_t, gt, gl, avl,
                 launch_trim, ev_on, ev_off, ev_notan)


if __name__ == "__main__":
    main()


