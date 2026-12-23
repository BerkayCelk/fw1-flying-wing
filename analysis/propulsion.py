"""
FW-1 first-order motor / propeller / battery matching ESTIMATE.

THIS IS AN ESTIMATE, NOT A FLIGHT PREDICTION.
There is no manufacturer thrust table for the SunnySky X2212 V3 980KV, so every
number here comes from a motor-constant model plus generic static prop
coefficients. The linear Ct(J)/Cp(J) decay is a placeholder. Bench testing with
a wattmeter is required before flight.

All design/datasheet numbers come from params.yaml; every modelling constant
that is not in params.yaml is declared below with an "ASSUMPTION" comment and
is also written into the JSON / Markdown outputs.

Motor model (SunnySky X2212 V3 980KV):
    Kv = 980 rpm/V, Rm = 0.092 ohm, I0 = 0.6 A (held constant, ASSUMPTION)
    Kt = 60 / (2 pi Kv)  [N*m/A]
    I  = (V_eff - rpm/Kv) / Rm ,  V_eff = V_pack - I * R_pack
Prop model:
    P_shaft = Cp rho n^3 D^5 ,  T = Ct rho n^2 D^4      (n in rev/s)
    static (J = 0): Ct = Ct0, Cp = Cp0
    cruise:         Ct(J) = Ct0 (1 - J/J0),  J0 = 1.1 pitch/D
                    Cp(J) = Cp0 (1 - 0.5 (J/J0)^2)        (ASSUMPTION)

Static equilibrium at full throttle is solved by bisection on n in (0, V*Kv/60):
motor shaft torque Kt (I - I0) equals prop torque Cp rho n^2 D^5 / (2 pi).

Runtime: .venv/bin/python analysis/propulsion.py
Outputs:
    analysis/results/propulsion.json
    analysis/results/propulsion.md
"""

import json
import math
from datetime import date
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "analysis" / "results"
PARAMS_PATH = ROOT / "params.yaml"

# --------------------------------------------------------------------------- #
# ASSUMPTIONS (constants not in params.yaml) — all flagged in the outputs
# --------------------------------------------------------------------------- #
MOTOR = {
    "model": "SunnySky X2212 V3 980KV",
    "Kv_rpm_per_V": 980.0,       # from params.yaml components.motor model name
    "Rm_ohm": 0.092,             # ASSUMPTION: winding resistance
    "I0_A": 0.6,                 # ASSUMPTION: no-load current at 10 V, held constant
    "max_cont_current_A": 26.0,  # listing value; flag threshold
}
ESC_EFF = 0.95                   # ASSUMPTION: ESC efficiency
ESC_MAX_CURRENT_A = 30.0         # Hobbywing Skywalker 30A V2; flag threshold
CELLS = 3                        # 3S LiPo
V_PACK_NOMINAL = 11.1            # ASSUMPTION: 3.7 V/cell under load
V_PACK_FRESH = 12.0              # ASSUMPTION: fresh pack (4.0 V/cell)
R_CELL_OHM = 0.006               # ASSUMPTION: 6 mOhm per cell
R_WIRING_OHM = 0.015             # ASSUMPTION: wiring + ESC lumped resistance
# R_pack below = pack IR + wiring/ESC, i.e. everything outside the motor.
R_PACK_OHM = CELLS * R_CELL_OHM + R_WIRING_OHM
BATTERY_CAPACITY_AH = 2.2
BATTERY_USABLE_FRACTION = 0.80   # from requirements
AIR_DENSITY_KGM3 = 1.225         # params.yaml env.rho_kgm3 (fallback)
G_MS2 = 9.81
SPEED_OF_SOUND_MS = 340.3        # ASSUMPTION: ISA sea level, 15 C
L_OVER_D_CRUISE = 8.0            # ASSUMPTION PLACEHOLDER; Phase B supplies real value
CRUISE_VOLTAGE = V_PACK_NOMINAL  # ASSUMPTION: cruise analysed at nominal pack voltage

PROPS = {
    # name: D [in], pitch [in], static Ct, static Cp
    # ASSUMPTION: typical APC thin-electric values, J = 0.
    "8x6E": dict(dia_in=8.0, pitch_in=6.0, Ct0=0.105, Cp0=0.060),
    "9x6E": dict(dia_in=9.0, pitch_in=6.0, Ct0=0.105, Cp0=0.055),
    "9x4.5E": dict(dia_in=9.0, pitch_in=4.5, Ct0=0.110, Cp0=0.045),
    "10x5E": dict(dia_in=10.0, pitch_in=5.0, Ct0=0.110, Cp0=0.045),
    "10x7E": dict(dia_in=10.0, pitch_in=7.0, Ct0=0.110, Cp0=0.070),
}


def load_params():
    with open(PARAMS_PATH) as f:
        return yaml.safe_load(f)


def assumptions_dict():
    return {
        "label": "ESTIMATE — first-order motor/prop/battery model; no manufacturer thrust table",
        "motor": {
            "Kv_rpm_per_V": MOTOR["Kv_rpm_per_V"],
            "Rm_ohm": MOTOR["Rm_ohm"],
            "I0_A": MOTOR["I0_A"],
            "I0_note": "ASSUMPTION: no-load current 0.6 A at 10 V, held constant over the operating range",
            "Kt_Nm_per_A": Kt,
            "max_cont_current_A": MOTOR["max_cont_current_A"],
        },
        "battery": {
            "cells": CELLS,
            "V_pack_nominal_V": V_PACK_NOMINAL,
            "V_pack_fresh_V": V_PACK_FRESH,
            "V_note": "ASSUMPTION: 3.7 V/cell nominal under load, 4.0 V/cell fresh",
            "R_cell_ohm": R_CELL_OHM,
            "R_wiring_esc_ohm": R_WIRING_OHM,
            "R_pack_total_ohm": R_PACK_OHM,
            "capacity_Ah": BATTERY_CAPACITY_AH,
            "usable_fraction": BATTERY_USABLE_FRACTION,
        },
        "esc": {"efficiency": ESC_EFF, "max_current_A": ESC_MAX_CURRENT_A},
        "prop_coefficients": {
            "source": "ASSUMPTION: typical APC thin-electric static Ct/Cp; no manufacturer data",
            "static": {k: {"Ct0": v["Ct0"], "Cp0": v["Cp0"]} for k, v in PROPS.items()},
            "cruise_decay": "ASSUMPTION: Ct(J)=Ct0*(1-J/J0), Cp(J)=Cp0*(1-0.5*(J/J0)^2), J0=1.1*pitch/D",
        },
        "cruise": {
            "L_over_D": L_OVER_D_CRUISE,
            "L_over_D_note": "ASSUMPTION PLACEHOLDER; Phase B supplies the real L/D",
            "voltage_V": CRUISE_VOLTAGE,
            "endurance_volume_note": "battery current from P_batt / V_pack_nominal; ESC efficiency applied to battery-side power",
        },
        "tip_mach": {"speed_of_sound_ms": SPEED_OF_SOUND_MS},
        "air_density_kgm3": AIR_DENSITY_KGM3,
        "gravity_ms2": G_MS2,
    }


Kt = 60.0 / (2.0 * math.pi * MOTOR["Kv_rpm_per_V"])
AIR_DENSITY_KGM3 = 1.225
G_MS2 = 9.81


def prop_geometry(p):
    D = p["dia_in"] * 0.0254
    pitch = p["pitch_in"] * 0.0254
    return D, pitch


def solve_static(prop, V_pack):
    """Full-throttle static equilibrium; returns dict or None if not solvable."""
    D, pitch = prop_geometry(prop)
    R_tot = MOTOR["Rm_ohm"] + R_PACK_OHM
    n_max = V_pack * MOTOR["Kv_rpm_per_V"] / 60.0

    def residual(n):
        I = (V_pack - n * 60.0 / MOTOR["Kv_rpm_per_V"]) / R_tot
        Q_motor = Kt * (I - MOTOR["I0_A"])
        Q_prop = prop["Cp0"] * AIR_DENSITY_KGM3 * n**2 * D**5 / (2.0 * math.pi)
        return Q_motor - Q_prop

    lo, hi = 0.0, n_max
    f_lo, f_hi = residual(lo), residual(hi)
    if f_lo <= 0.0:
        return None  # cannot even overcome no-load loss
    if f_hi >= 0.0:
        return None  # no bracket (should not happen)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    n = 0.5 * (lo + hi)

    I = (V_pack - n * 60.0 / MOTOR["Kv_rpm_per_V"]) / R_tot
    V_eff = V_pack - I * R_PACK_OHM
    Q_prop = prop["Cp0"] * AIR_DENSITY_KGM3 * n**2 * D**5 / (2.0 * math.pi)
    P_shaft = Q_prop * 2.0 * math.pi * n
    P_motor_elec = V_eff * I
    P_batt = P_motor_elec / ESC_EFF
    T = prop["Ct0"] * AIR_DENSITY_KGM3 * n**2 * D**4
    v_tip = math.pi * D * n
    return dict(
        rpm=n * 60.0,
        n_rev_s=n,
        current_A=I,
        V_eff_V=V_eff,
        P_motor_elec_W=P_motor_elec,
        P_batt_W=P_batt,
        P_shaft_W=P_shaft,
        thrust_N=T,
        thrust_g=T / G_MS2 * 1000.0,
        torque_Nm=Q_prop,
        eta_motor=P_shaft / P_motor_elec if P_motor_elec > 0 else float("nan"),
        eta_total=P_shaft / P_batt if P_batt > 0 else float("nan"),
        tip_speed_ms=v_tip,
        tip_mach=v_tip / SPEED_OF_SOUND_MS,
        pitch_speed_ms=n * pitch,
        pitch_speed_over_v_cruise=None,  # filled later
        flags=[],
    )


def solve_cruise(prop, V_pack, T_req, v_cruise):
    """Partial-throttle cruise point for required thrust T_req at v_cruise."""
    D, pitch = prop_geometry(prop)
    J0 = 1.1 * pitch / D
    Ct0, Cp0 = prop["Ct0"], prop["Cp0"]
    a = Ct0 * AIR_DENSITY_KGM3 * D**4
    b = -Ct0 * AIR_DENSITY_KGM3 * D**3 * v_cruise / J0
    disc = b * b + 4.0 * a * T_req
    if disc < 0.0 or a <= 0.0:
        return {"feasible": False, "reason": "no positive thrust root"}
    n = (-b + math.sqrt(disc)) / (2.0 * a)
    if n <= 0.0:
        return {"feasible": False, "reason": "non-positive rpm"}
    J = v_cruise / (n * D)
    if J >= J0:
        return {"feasible": False, "reason": f"J={J:.3f} >= J0={J0:.3f}: prop cannot make required thrust at this speed"}
    Ct = Ct0 * (1.0 - J / J0)
    Cp = Cp0 * (1.0 - 0.5 * (J / J0) ** 2)
    P_shaft = Cp * AIR_DENSITY_KGM3 * n**3 * D**5
    Q = P_shaft / (2.0 * math.pi * n)
    I = Q / Kt + MOTOR["I0_A"]
    V_eff = n * 60.0 / MOTOR["Kv_rpm_per_V"] + I * MOTOR["Rm_ohm"]
    throttle = V_eff / V_pack
    P_motor_elec = V_eff * I
    P_batt = P_motor_elec / ESC_EFF
    I_batt = P_batt / V_pack
    usable_Ah = BATTERY_CAPACITY_AH * BATTERY_USABLE_FRACTION
    endurance_min = usable_Ah / I_batt * 60.0
    V_pack_load = V_pack - I_batt * R_PACK_OHM
    throttle_load = V_eff / V_pack_load
    thrust_out = Ct * AIR_DENSITY_KGM3 * n**2 * D**4
    return dict(
        feasible=bool(throttle_load <= 1.0),
        rpm=n * 60.0,
        advance_ratio_J=J,
        J0=J0,
        Ct=Ct,
        Cp=Cp,
        thrust_N=thrust_out,
        thrust_required_N=T_req,
        P_shaft_W=P_shaft,
        P_motor_elec_W=P_motor_elec,
        P_batt_W=P_batt,
        current_motor_A=I,
        current_battery_A=I_batt,
        V_eff_V=V_eff,
        V_pack_load_V=V_pack_load,
        throttle_effective=V_eff / V_pack,
        throttle_at_load=throttle_load,
        eta_motor=P_shaft / P_motor_elec if P_motor_elec > 0 else float("nan"),
        eta_total=P_shaft / P_batt if P_batt > 0 else float("nan"),
        endurance_min=endurance_min if throttle_load <= 1.0 else None,
        pitch_speed_ms=n * pitch,
        note=("thrust root exists but requires more than full throttle"
              if throttle_load > 1.0 else ""),
    )


def fmt(x, nd=2):
    return f"{x:.{nd}f}"


def main():
    global AIR_DENSITY_KGM3, G_MS2
    params = load_params()
    AIR_DENSITY_KGM3 = params["env"]["rho_kgm3"]
    G_MS2 = params["env"]["g_ms2"]
    mass_nom = params["phaseB"]["mass_nominal_kg"]
    mass_mtow = params["phaseB"]["mass_mtow_kg"]
    tw_min = params["requirements"]["t_over_w_static_min"]
    v_cruise = params["requirements"]["v_cruise_ms"]

    voltages = {"nominal_11.1V": V_PACK_NOMINAL, "fresh_12.0V": V_PACK_FRESH}
    static = {}
    for vname, V in voltages.items():
        static[vname] = {}
        for pname, prop in PROPS.items():
            r = solve_static(prop, V)
            if r is None:
                static[vname][pname] = {"solvable": False}
                continue
            r["solvable"] = True
            r["tw_nominal"] = r["thrust_N"] / (mass_nom * G_MS2)
            r["tw_mtow"] = r["thrust_N"] / (mass_mtow * G_MS2)
            r["pitch_speed_over_v_cruise"] = r["pitch_speed_ms"] / v_cruise
            if r["current_A"] > MOTOR["max_cont_current_A"]:
                r["flags"].append(f"current > {MOTOR['max_cont_current_A']:.0f} A motor continuous limit")
            if r["current_A"] > ESC_MAX_CURRENT_A:
                r["flags"].append(f"current > {ESC_MAX_CURRENT_A:.0f} A ESC limit")
            static[vname][pname] = r

    # Best props: full throttle at nominal voltage must meet T/W at MTOW and
    # stay within motor/ESC current limits. Prefer lower current.
    def lower_is_better(name):
        return static["nominal_11.1V"][name]["current_A"]

    eligible = [
        name for name, r in static["nominal_11.1V"].items()
        if r.get("solvable")
        and r["tw_mtow"] >= tw_min
        and r["current_A"] <= MOTOR["max_cont_current_A"]
        and r["current_A"] <= ESC_MAX_CURRENT_A
    ]
    eligible.sort(key=lower_is_better)
    best = eligible[:2]
    cur = static["nominal_11.1V"]
    if len(best) < 2:
        # widen: rank by T/W then current, mark clearly as failing a gate
        remaining = [n for n in PROPS if n not in best and static["nominal_11.1V"][n].get("solvable")]
        remaining.sort(key=lambda n: (-static["nominal_11.1V"][n]["tw_mtow"],
                                      static["nominal_11.1V"][n]["current_A"]))
        best += remaining[: 2 - len(best)]
        best_note = "fewer than 2 props met all gates; selection completed with best remaining props (see flags)"
    else:
        best_note = "Both props meet T/W at MTOW and current limits at nominal voltage"

    T_req = mass_nom * G_MS2 / L_OVER_D_CRUISE
    cruise = {}
    for name in best:
        cruise[name] = solve_cruise(PROPS[name], CRUISE_VOLTAGE, T_req, v_cruise)

    out = {
        "meta": {
            "title": "FW-1 propulsion estimate",
            "status": "ESTIMATE — not a flight prediction; bench test with a wattmeter required before flight",
            "date": date.today().isoformat(),
            "script": "analysis/propulsion.py",
            "params_yaml": "params.yaml",
            "prop_model": "P_shaft = Cp rho n^3 D^5 ; T = Ct rho n^2 D^4 (n in rev/s)",
        },
        "assumptions": assumptions_dict(),
        "inputs": {
            "mass_nominal_kg": mass_nom,
            "mass_mtow_kg": mass_mtow,
            "tw_static_min": tw_min,
            "v_cruise_ms": v_cruise,
            "L_over_D_cruise": L_OVER_D_CRUISE,
            "cruise_thrust_required_N": T_req,
        },
        "static": static,
        "best_props": {"selected": best, "note": best_note},
        "cruise": cruise,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with open(RESULTS_DIR / "propulsion.json", "w") as f:
        json.dump(out, f, indent=2)

    write_markdown(out)
    print(json.dumps(out["static"], indent=2))
    print(json.dumps(out["best_props"], indent=2))
    print(json.dumps(out["cruise"], indent=2))


def write_markdown(out):
    L = []
    L.append("# FW-1 propulsion estimate — ESTIMATE, NOT A FLIGHT PREDICTION\n")
    L.append("First-order motor/propeller/battery matching. There is **no manufacturer thrust "
             "table** for the SunnySky X2212 V3 980KV: results come from the motor-constant "
             "model plus generic static prop coefficients (linear Ct/Cp decay). "
             "**Bench testing with a wattmeter is required before flight.**\n")
    L.append(f"Generated by `analysis/propulsion.py` on {out['meta']['date']}.\n")
    inp = out["inputs"]
    L.append(f"- Mass nominal: {inp['mass_nominal_kg']} kg; MTOW: {inp['mass_mtow_kg']} kg")
    L.append(f"- Static T/W gate at MTOW: {inp['tw_static_min']}")
    L.append(f"- Cruise speed: {inp['v_cruise_ms']} m/s; L/D = {inp['L_over_D_cruise']} "
             f"(ASSUMPTION placeholder, Phase B supplies real value) -> "
             f"required thrust {inp['cruise_thrust_required_N']:.2f} N\n")

    for vname, V in (("Nominal pack (11.1 V)", "nominal_11.1V"),
                     ("Fresh pack (12.0 V)", "fresh_12.0V")):
        L.append(f"## Static full throttle — {vname}\n")
        L.append("| Prop | rpm | Current [A] | P_elec motor [W] | P_batt [W] | Thrust [N] | Thrust [g] "
                 "| T/W nominal | T/W MTOW | eta motor | Tip Mach | Pitch speed [m/s] | Flags |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for name, r in out["static"][V].items():
            if not r.get("solvable"):
                L.append(f"| {name} | no equilibrium | - | - | - | - | - | - | - | - | - | - | - |")
                continue
            flags = "; ".join(r["flags"]) if r["flags"] else "-"
            L.append(
                f"| {name} | {fmt(r['rpm'], 0)} | {fmt(r['current_A'])} | {fmt(r['P_motor_elec_W'], 1)} "
                f"| {fmt(r['P_batt_W'], 1)} | {fmt(r['thrust_N'])} | {fmt(r['thrust_g'], 0)} "
                f"| {fmt(r['tw_nominal'])} | {fmt(r['tw_mtow'])} | {fmt(r['eta_motor'], 3)} "
                f"| {fmt(r['tip_mach'], 3)} | {fmt(r['pitch_speed_ms'])} | {flags} |"
            )
        L.append("")

    L.append("## Best props (nominal 11.1 V)\n")
    L.append(f"Selection: T/W >= {inp['tw_static_min']} at MTOW, current within motor "
             f"(26 A) and ESC (30 A) limits, preferring lower current. "
             f"Selected: **{', '.join(out['best_props']['selected'])}**. "
             f"{out['best_props']['note']}.\n")

    L.append("## Cruise (partial throttle, nominal pack 11.1 V)\n")
    L.append(f"Required thrust = m g / (L/D) = {inp['cruise_thrust_required_N']:.2f} N "
             f"at V = {inp['v_cruise_ms']} m/s (L/D = {inp['L_over_D_cruise']}, ASSUMPTION).\n")
    L.append("| Prop | rpm | J | Ct | Cp | Throttle (eff.) | I motor [A] | I battery [A] "
             "| P_shaft [W] | P_batt [W] | eta total | Endurance [min] | Pitch speed [m/s] | Notes |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name, r in out["cruise"].items():
        if not r.get("feasible"):
            reason = r.get("reason") or r.get("note") or "infeasible"
            if "endurance_min" in r and r.get("endurance_min") is not None:
                pass
            L.append(f"| {name} | {fmt(r.get('rpm', float('nan')), 0)} | "
                     f"{fmt(r.get('advance_ratio_J', float('nan')), 3)} | - | - | - | - | - | - | - | - | - | - | {reason} |")
            continue
        L.append(
            f"| {name} | {fmt(r['rpm'], 0)} | {fmt(r['advance_ratio_J'], 3)} | {fmt(r['Ct'], 4)} "
            f"| {fmt(r['Cp'], 4)} | {fmt(r['throttle_effective'], 3)} | {fmt(r['current_motor_A'])} "
            f"| {fmt(r['current_battery_A'])} | {fmt(r['P_shaft_W'], 1)} | {fmt(r['P_batt_W'], 1)} "
            f"| {fmt(r['eta_total'], 3)} | {fmt(r['endurance_min'], 1)} "
            f"| {fmt(r['pitch_speed_ms'])} | {r.get('note') or '-'} |"
        )
    L.append("")
    L.append(f"Endurance uses 80 % of {BATTERY_CAPACITY_AH:.1f} Ah "
             f"({BATTERY_CAPACITY_AH * BATTERY_USABLE_FRACTION:.3f} Ah usable); "
             "battery current from P_batt / V_pack nominal.\n")

    L.append("## Assumptions (all non-params.yaml constants)\n")
    a = out["assumptions"]
    L.append("- Motor: Kv = 980 rpm/V, Rm = 0.092 ohm, I0 = 0.6 A held constant (ASSUMPTION).")
    L.append("- Battery: 3S; 11.1 V nominal under load (3.7 V/cell) and 12.0 V fresh (4.0 V/cell) — ASSUMPTIONS.")
    L.append(f"- Pack IR 3 x 6 mOhm + wiring/ESC 15 mOhm = {a['battery']['R_pack_total_ohm'] * 1000:.0f} mOhm — ASSUMPTION.")
    L.append(f"- ESC efficiency {ESC_EFF} (applied battery-side; lumped 15 mOhm resistance is separate) — ASSUMPTION.")
    L.append("- Static Ct/Cp per prop are typical APC thin-electric values, J = 0 — ASSUMPTIONS, not manufacturer data.")
    L.append("- Ct(J)=Ct0 (1 - J/J0), Cp(J)=Cp0 (1 - 0.5 (J/J0)^2), J0 = 1.1 pitch/D — ASSUMPTION.")
    L.append(f"- L/D = {L_OVER_D_CRUISE} at cruise is a PLACEHOLDER; Phase B supplies the real value.")
    L.append(f"- Speed of sound {SPEED_OF_SOUND_MS} m/s (ISA sea level) for tip Mach — ASSUMPTION.")
    L.append("- No thrust, torque, or pitch-speed correction for prop blockage or fuselage/wing wake.")
    L.append("- Motor temperature, timing, and efficiency variation are not modelled.\n")
    L.append("**Bench testing with a wattmeter (current, voltage, thrust stand) is required "
             "before flight; do not treat these numbers as validated.**")

    with open(RESULTS_DIR / "propulsion.md", "w") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
