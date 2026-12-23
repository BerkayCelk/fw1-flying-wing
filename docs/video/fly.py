#!/usr/bin/env python3
"""Fly the JSBSim model through the video manoeuvre and log it at 30 fps.

A small attitude/altitude autopilot flies a right turn, a left turn and a
roll-out, then releases the elevator for an open-loop pitch doublet.

Run:  .venv/bin/python docs/video/fly.py
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "sim"))
import validate_jsbsim as V                                        # noqa: E402

FPS = 30
ALTITUDE_M = 30.0
DURATION_S = 17.0
DOUBLET_T_S, DOUBLET_HALF_S, DOUBLET_DEG = 13.0, 0.25, 3.0
BANK_KEYS = [(0, 0), (1.2, 0), (2.4, 35), (5.0, 35), (7.0, -35), (9.6, -35), (11.0, 0), (99, 0)]
COLUMNS = ["t", "north", "east", "alt", "phi", "theta", "psi", "left", "right", "rpm", "speed", "alpha"]


def smooth_keys(t, keys):
    for (t0, a), (t1, b) in zip(keys, keys[1:]):
        if t0 <= t <= t1:
            s = (t - t0) / (t1 - t0)
            return a + (b - a) * s * s * (3 - 2 * s)
    return keys[-1][1]


def main():
    V.H_TRIM = ALTITUDE_M
    fdm, trim = V.trim_level(verbose=False)
    V.spin_and_set(fdm, ALTITUDE_M, V.V_TRIM, trim["alpha_deg"], trim["alpha_deg"],
                   trim["elev_deg"], trim["ail_deg"], trim["thr"])
    theta0 = np.radians(trim["alpha_deg"])
    north = east = integral = 0.0
    held = trim["elev_deg"]
    rows = []
    for k in range(int(DURATION_S / V.DT)):
        t = k * V.DT
        phi, theta = fdm["attitude/phi-rad"], fdm["attitude/theta-rad"]
        p, q = fdm["velocities/p-aero-rad_sec"], fdm["velocities/q-aero-rad_sec"]
        alt, climb = fdm["position/h-sl-meters"], -fdm["velocities/v-down-fps"] * V.FT
        if k % 4 == 0:
            rows.append([t, north, east, alt, phi, theta, fdm["attitude/psi-rad"],
                         fdm["fcs/elevon-left-pos-rad"], fdm["fcs/elevon-right-pos-rad"],
                         fdm["fcs/prop-rpm"], fdm["velocities/vt-fps"] * V.FT, fdm["aero/alpha-deg"]])
        bank_error = np.radians(smooth_keys(t, BANK_KEYS)) - phi
        fdm["fcs/aileron-cmd-norm"] = float(np.clip(
            trim["ail_deg"] / V.AIL_MAX + 0.45 * bank_error - 0.06 * p, -1, 1))
        if t < DOUBLET_T_S:
            error = ALTITUDE_M - alt
            integral += error * V.DT
            theta_ref = theta0 + np.clip(0.05 * error - 0.06 * climb + 0.02 * integral, -0.2, 0.2) \
                + 0.35 * (1 / max(np.cos(phi), 0.5) - 1)
            elevator = trim["elev_deg"] - np.degrees(0.5 * (theta_ref - theta) - 0.04 * q)
            held += (elevator - held) * V.DT / 0.5
        else:                                   # open loop: elevator frozen, doublet on top
            since = t - DOUBLET_T_S
            elevator = held + (DOUBLET_DEG if since < DOUBLET_HALF_S else
                               -DOUBLET_DEG if since < 2 * DOUBLET_HALF_S else 0.0)
        fdm["fcs/elevator-cmd-norm"] = float(np.clip(elevator / V.AIL_MAX, -1, 1))
        fdm["fcs/throttle-cmd-norm"] = float(np.clip(
            trim["thr"] + 0.10 * (V.V_TRIM - fdm["velocities/vt-fps"] * V.FT)
            + 0.35 * (1 / max(np.cos(phi), 0.5) - 1), 0, 1))
        fdm.run()
        north += fdm["velocities/v-north-fps"] * V.FT * V.DT
        east += fdm["velocities/v-east-fps"] * V.FT * V.DT
    rows = np.array(rows)
    (HERE / "build").mkdir(exist_ok=True)
    np.savez(HERE / "build" / "flight.npz", rows=rows, columns=COLUMNS)
    for i in range(0, len(rows), 15):
        r = rows[i]
        print("t=%5.2f alt=%5.1f V=%4.1f bank=%+6.1f pitch=%+5.1f hdg=%6.1f elevons=%+5.1f/%+5.1f alpha=%4.1f"
              % (r[0], r[3], r[10], *np.degrees([r[4], r[5], r[6], r[7], r[8]]), r[11]))


if __name__ == "__main__":
    main()
