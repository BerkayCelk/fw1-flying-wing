"""
FW-1 Phase A planform trade study with mass closure.

Sweeps span b in {1.1, 1.2, 1.3, 1.4} m, wing area S from 0.18 to 0.32 m^2 (step
0.01 m^2), and taper lambda in {0.40, 0.50, 0.60}, with LE sweep fixed at 25 deg.
All design/datasheet numbers come from params.yaml; every modelling constant that
is not in params.yaml is declared below with an "ASSUMPTION" comment.

Geometry (trapezoidal half-wings mirrored at the symmetry plane, no center body):
    c_r = 2S / (b (1 + lambda));  c_t = lambda c_r;  AR = b^2 / S
    MAC = (2/3) c_r (1 + lambda + lambda^2) / (1 + lambda)
    y_MAC = (b/6) (1 + 2 lambda) / (1 + lambda)
    x_LE,MAC = y_MAC tan(Lambda_LE)

Mass model (direct sum, no iteration):
    S_wet_wing = 2.04 S;  S_wet_fins = 0.06 S
    skin   = (S_wet_wing + S_wet_fins) t_skin rho_LW-PLA
    ribs   = 0.70 * skin
    spar   = A_tube * (0.9 b) * rho_CF
    fixed  = sum(component mass * qty) + all allowances from params.yaml
    m_total = fixed + airframe

Performance is evaluated at m_total and at mtow_design_kg.
Feasibility flags (endurance checked at m_total; V_stall explicitly at MTOW):
    c_root <= c_root_max_mm ; preferred: c_root <= 250 mm
    V_stall(MTOW) <= v_stall_max_ms
    endurance(m_total) >= endurance_min_min
    Re_tip at V_stall(MTOW) >= 60 000
    5 <= AR <= 9

Runtime: .venv/bin/python analysis/phaseA_sizing.py
Outputs:
    analysis/results/phaseA_sizing.csv
    analysis/results/phaseA_sizing_feasible.md
    analysis/results/phaseA_sizing.png
    analysis/results/phaseA_vlm_top5.json
"""

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
import aerosandbox as asb

ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "analysis" / "results"
PARAMS_PATH = ROOT / "params.yaml"

# --------------------------------------------------------------------------- #
# ASSUMPTIONS (constants not in params.yaml)
# --------------------------------------------------------------------------- #
WETTED_AREA_FACTOR = 2.04         # ASSUMPTION: wing wetted area / reference area (top+bottom)
FIN_WETTED_FRACTION = 0.06        # ASSUMPTION: fin wetted area / wing reference area
T_SKIN_M = 0.0006                 # ASSUMPTION: skin thickness 0.6 mm
RIB_SPAR_JOINT_FRACTION = 0.70    # ASSUMPTION: ribs/spar boxes/joints = 0.70 * skin mass
SPAR_OD_M = 0.008                 # ASSUMPTION: carbon tube OD 8 mm
SPAR_ID_M = 0.006                 # ASSUMPTION: carbon tube ID 6 mm
SPAR_LENGTH_FACTOR = 0.9          # ASSUMPTION: spar length = 0.9 * span
CLMAX_TRIM = 0.70                 # ASSUMPTION: trimmed CLmax, refined in Phase B
CD0_CRUISE = 0.028                # ASSUMPTION: zero-lift drag coefficient at cruise
OSWALD_E = 0.85                   # ASSUMPTION: Oswald span efficiency
ETA_PROP = 0.60                   # ASSUMPTION: propulsive efficiency
ETA_MOTOR = 0.80                  # ASSUMPTION: motor efficiency
ETA_ESC = 0.95                    # ASSUMPTION: ESC efficiency
BATTERY_USABLE_FRACTION = 0.80    # given in requirements (80 % usable)
MIN_RE_TIP_STALL = 60000          # ASSUMPTION: low-Re floor for the tip section
C_ROOT_PREFERRED_MM = 250.0       # preferred root chord (constraints.c_root_max_mm = 300)
AR_MIN, AR_MAX = 5.0, 9.0         # ASSUMPTION: acceptable aspect-ratio window
# VLM settings validated in analysis/vlm_validation.py
VLM_SPANWISE_PANELS = 48
VLM_CHORDWISE_PANELS = 12
VLM_ALIGN_WAKE = True


def load_params():
    with open(PARAMS_PATH) as f:
        return yaml.safe_load(f)


def planform(b, area, taper, sweep_le_deg):
    """Trapezoidal wing geometry (no center body)."""
    c_root = 2.0 * area / (b * (1.0 + taper))
    c_tip = taper * c_root
    mac = (2.0 / 3.0) * c_root * (1.0 + taper + taper**2) / (1.0 + taper)
    y_mac = (b / 6.0) * (1.0 + 2.0 * taper) / (1.0 + taper)
    x_le_mac = y_mac * math.tan(math.radians(sweep_le_deg))
    return dict(
        c_root_m=c_root,
        c_tip_m=c_tip,
        aspect_ratio=b**2 / area,
        mac_m=mac,
        y_mac_m=y_mac,
        x_le_mac_m=x_le_mac,
    )


def fixed_mass(params):
    """Sum of component masses (with qty) plus every allowance in params.yaml."""
    comps = params["components"]
    items = {}
    total_g = 0.0
    for name, comp in comps.items():
        if name == "allowances":
            continue
        if "mass_g" not in comp:
            continue
        qty = comp.get("qty", 1)
        m = float(comp["mass_g"]) * qty
        items[name] = m
        total_g += m
    for name, m in comps["allowances"].items():
        items[name] = float(m)
        total_g += float(m)
    return total_g / 1000.0, items


def airframe_mass(params, area, span):
    rho_lw = float(params["materials"]["lw_pla_foamed_gcm3"]) * 1000.0  # kg/m^3
    rho_cf = float(params["materials"]["cf_tube_gcm3"]) * 1000.0        # kg/m^3
    skin_area = (WETTED_AREA_FACTOR + FIN_WETTED_FRACTION) * area
    skin = skin_area * T_SKIN_M * rho_lw
    ribs = RIB_SPAR_JOINT_FRACTION * skin
    tube_area = math.pi / 4.0 * (SPAR_OD_M**2 - SPAR_ID_M**2)
    spar = tube_area * (SPAR_LENGTH_FACTOR * span) * rho_cf
    return dict(
        skin_mass_kg=skin,
        ribs_mass_kg=ribs,
        spar_mass_kg=spar,
        airframe_mass_kg=skin + ribs + spar,
    )


def performance(params, mass_kg, area, b, c_root, c_tip, aspect_ratio):
    rho = float(params["env"]["rho_kgm3"])
    mu = float(params["env"]["mu_Pas"])
    g = float(params["env"]["g_ms2"])
    v_cruise = float(params["requirements"]["v_cruise_ms"])
    energy_wh = float(params["components"]["battery"]["energy_Wh"])

    weight = mass_kg * g
    ws = weight / area
    wing_loading_gdm2 = mass_kg * 1000.0 / (area * 100.0)  # 1 m^2 = 100 dm^2

    v_stall = math.sqrt(2.0 * weight / (rho * area * CLMAX_TRIM))
    re_root_stall = rho * v_stall * c_root / mu
    re_tip_stall = rho * v_stall * c_tip / mu
    re_root_cruise = rho * v_cruise * c_root / mu
    re_tip_cruise = rho * v_cruise * c_tip / mu

    cl_cruise = 2.0 * weight / (rho * v_cruise**2 * area)
    cd_cruise = CD0_CRUISE + cl_cruise**2 / (math.pi * OSWALD_E * aspect_ratio)
    ld = cl_cruise / cd_cruise
    drag = 0.5 * rho * v_cruise**2 * area * cd_cruise
    p_aero = drag * v_cruise
    p_el = p_aero / (ETA_PROP * ETA_MOTOR * ETA_ESC)
    endurance_min = BATTERY_USABLE_FRACTION * energy_wh / p_el * 60.0

    return dict(
        ws_nm2=ws,
        wing_loading_gdm2=wing_loading_gdm2,
        v_stall_ms=v_stall,
        re_root_stall=re_root_stall,
        re_tip_stall=re_tip_stall,
        re_root_cruise=re_root_cruise,
        re_tip_cruise=re_tip_cruise,
        cl_cruise=cl_cruise,
        cd_cruise=cd_cruise,
        ld_cruise=ld,
        drag_n=drag,
        p_aero_w=p_aero,
        p_el_w=p_el,
        endurance_min=endurance_min,
    )


def vlm_case(b, area, taper, c_root, c_tip, sweep_le_deg, mac, velocity, airfoil):
    """CL_alpha and neutral point with the validated VLM settings."""
    x_tip = (b / 2.0) * math.tan(math.radians(sweep_le_deg))
    wing = asb.Wing(
        name="fw1_wing",
        symmetric=True,
        xsecs=[
            asb.WingXSec(xyz_le=[0.0, 0.0, 0.0], chord=c_root, twist=0.0, airfoil=airfoil),
            asb.WingXSec(xyz_le=[x_tip, b / 2.0, 0.0], chord=c_tip, twist=0.0, airfoil=airfoil),
        ],
    )
    airplane = asb.Airplane(
        name="fw1",
        xyz_ref=[0.0, 0.0, 0.0],  # root LE
        wings=[wing],
        s_ref=area,
        c_ref=mac,
        b_ref=b,
    )
    cl, cm = [], []
    for alpha_deg in (0.0, 2.0, 4.0):
        op = asb.OperatingPoint(velocity=velocity, alpha=alpha_deg)
        vlm = asb.VortexLatticeMethod(
            airplane=airplane,
            op_point=op,
            xyz_ref=[0.0, 0.0, 0.0],
            spanwise_resolution=VLM_SPANWISE_PANELS,
            chordwise_resolution=VLM_CHORDWISE_PANELS,
            align_trailing_vortices_with_wind=VLM_ALIGN_WAKE,
        )
        res = vlm.run()
        cl.append(float(res["CL"]))
        cm.append(float(res["Cm"]))
    cl_alpha = float(np.polyfit(np.radians([0.0, 2.0, 4.0]), cl, 1)[0])
    dcm_dcl = float(np.polyfit(cl, cm, 1)[0])
    x_np_m = -dcm_dcl * mac  # x_ref = 0 (root LE)
    return dict(
        CL_alpha_per_rad=cl_alpha,
        dCm_dCL=dcm_dcl,
        x_np_m=x_np_m,
        x_np_mm=1000.0 * x_np_m,
        x_np_pct_mac=100.0 * x_np_m / mac,
        CL_at_alpha_deg={str(a): v for a, v in zip((0.0, 2.0, 4.0), cl)},
        Cm_at_alpha_deg={str(a): v for a, v in zip((0.0, 2.0, 4.0), cm)},
    )


def main():
    params = load_params()
    req = params["requirements"]
    cons = params["constraints"]
    g = float(params["env"]["g_ms2"])
    v_cruise = float(req["v_cruise_ms"])
    mtow = float(req["mtow_design_kg"])
    v_stall_max = float(req["v_stall_max_ms"])
    endurance_min_required = float(req["endurance_min_min"])
    c_root_max_mm = float(cons["c_root_max_mm"])

    b_grid = [1.1, 1.2, 1.3, 1.4]
    area_grid = [round(0.18 + 0.01 * i, 2) for i in range(15)]  # 0.18 .. 0.32
    taper_grid = [0.40, 0.50, 0.60]
    sweep_le = 25.0

    fixed_kg, fixed_items = fixed_mass(params)
    print(f"Fixed mass (components + allowances): {fixed_kg * 1000:.1f} g")
    print("  " + ", ".join(f"{k}={v:.1f} g" for k, v in fixed_items.items()))
    print(f"Grid: {len(b_grid)} spans x {len(area_grid)} areas x {len(taper_grid)} tapers "
          f"= {len(b_grid) * len(area_grid) * len(taper_grid)} points\n")

    rows = []
    for b in b_grid:
        for area in area_grid:
            for taper in taper_grid:
                geo = planform(b, area, taper, sweep_le)
                c_root = geo["c_root_m"]
                c_tip = geo["c_tip_m"]
                ar = geo["aspect_ratio"]
                masses = airframe_mass(params, area, b)
                m_total = fixed_kg + masses["airframe_mass_kg"]

                perf_total = performance(params, m_total, area, b, c_root, c_tip, ar)
                perf_mtow = performance(params, mtow, area, b, c_root, c_tip, ar)

                c_root_mm = c_root * 1000.0
                flag_c_root = c_root_mm <= c_root_max_mm
                flag_c_root_pref = c_root_mm <= C_ROOT_PREFERRED_MM
                flag_v_stall = perf_mtow["v_stall_ms"] <= v_stall_max
                flag_endurance = perf_total["endurance_min"] >= endurance_min_required
                flag_endurance_mtow = perf_mtow["endurance_min"] >= endurance_min_required
                flag_re_tip = perf_mtow["re_tip_stall"] >= MIN_RE_TIP_STALL
                flag_ar = AR_MIN <= ar <= AR_MAX
                feasible = bool(
                    flag_c_root and flag_v_stall and flag_endurance
                    and flag_re_tip and flag_ar
                )

                row = dict(
                    b_m=b,
                    S_m2=area,
                    taper=taper,
                    sweep_le_deg=sweep_le,
                    c_root_m=c_root,
                    c_root_mm=c_root_mm,
                    c_tip_m=c_tip,
                    AR=ar,
                    MAC_m=geo["mac_m"],
                    y_MAC_m=geo["y_mac_m"],
                    x_LE_MAC_m=geo["x_le_mac_m"],
                    **masses,
                    fixed_mass_kg=fixed_kg,
                    m_total_kg=m_total,
                )
                for prefix, perf in (("mtot", perf_total), ("mtow", perf_mtow)):
                    for key, val in perf.items():
                        row[f"{prefix}_{key}"] = val
                row.update(
                    flag_c_root_300=bool(flag_c_root),
                    flag_c_root_250_pref=bool(flag_c_root_pref),
                    flag_v_stall_mtow=bool(flag_v_stall),
                    flag_endurance_mtot=bool(flag_endurance),
                    flag_endurance_mtow=bool(flag_endurance_mtow),
                    flag_re_tip_stall=bool(flag_re_tip),
                    flag_ar=bool(flag_ar),
                    feasible=bool(feasible),
                )
                rows.append(row)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------ CSV
    csv_path = RESULTS_DIR / "phaseA_sizing.csv"
    fieldnames = list(rows[0].keys())
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                k: (round(v, 6) if isinstance(v, float) else v)
                for k, v in row.items()
            })
    print(f"Wrote {csv_path} ({len(rows)} rows)")

    # ------------------------------------------------------------ Feasible MD
    feasible_rows = [r for r in rows if r["feasible"]]
    # Primary sort: cruise L/D at m_total, descending. Lambda does not enter L/D or
    # the mass model, so exact ties are common; break them deterministically by
    # preferring c_root <= 250 mm, then by taper.
    feasible_rows.sort(key=lambda r: (
        -r["mtot_ld_cruise"],
        not r["flag_c_root_250_pref"],
        r["taper"],
    ))
    top25 = feasible_rows[:25]

    md_path = RESULTS_DIR / "phaseA_sizing_feasible.md"
    with open(md_path, "w") as f:
        f.write("# FW-1 Phase A -- feasible planform points\n\n")
        f.write(f"Grid: b = {b_grid} m, S = 0.18..0.32 m^2 (0.01 step), "
                f"lambda = {taper_grid}, LE sweep = {sweep_le} deg.\n\n")
        f.write(f"Total points: {len(rows)}; feasible: {len(feasible_rows)}. "
                f"Sorted by cruise L/D at m_total (descending), top {len(top25)} shown. "
                f"Equal L/D values are tied (lambda does not enter L/D or mass); ties are "
                f"broken by preferred c_root <= 250 mm, then taper.\n\n")
        f.write("Feasibility: c_root <= 300 mm, V_stall at MTOW <= "
                f"{v_stall_max} m/s, endurance at m_total >= {endurance_min_required} min, "
                f"Re_tip at V_stall >= {MIN_RE_TIP_STALL:.0f}, "
                f"{AR_MIN} <= AR <= {AR_MAX}.\n\n")
        f.write("| # | b [m] | S [m2] | lam | AR | c_root [mm] | c_r<=250 | m_tot [kg] | "
                "m_tot [g/dm2] | V_stall MTOW [m/s] | CL_cr | L/D m_tot | L/D MTOW | "
                "P_el [W] | end. [min] |\n")
        f.write("|---|-------|--------|-----|----|-------------|----------|------------|"
                "---------------|-------------------|-------|-----------|----------|"
                "-----------|-------------|\n")
        for i, r in enumerate(top25, 1):
            f.write(
                f"| {i} | {r['b_m']:.2f} | {r['S_m2']:.2f} | {r['taper']:.2f} | "
                f"{r['AR']:.2f} | {r['c_root_mm']:.1f} | "
                f"{'yes' if r['flag_c_root_250_pref'] else 'no'} | "
                f"{r['m_total_kg']:.3f} | {r['mtot_wing_loading_gdm2']:.1f} | "
                f"{r['mtow_v_stall_ms']:.2f} | {r['mtot_cl_cruise']:.3f} | "
                f"{r['mtot_ld_cruise']:.2f} | {r['mtow_ld_cruise']:.2f} | "
                f"{r['mtot_p_el_w']:.1f} | {r['mtot_endurance_min']:.1f} |\n"
            )
        f.write("\nL/D at m_total is the sort key; L/D at MTOW is the conservative variant.\n")
    print(f"Wrote {md_path} ({len(top25)} rows)")

    # ------------------------------------------------------------------ PNG
    rho = float(params["env"]["rho_kgm3"])
    plot_taper = 0.50
    plot_rows = [r for r in rows if abs(r["taper"] - plot_taper) < 1e-9]
    fig, ax = plt.subplots(figsize=(8.0, 5.5))
    colors = plt.cm.viridis(np.linspace(0.05, 0.85, len(b_grid)))

    # V_stall at a fixed mass depends only on S, not on span. At MTOW the curve is
    # therefore identical for every span; at each point's own m_total the difference
    # is a fraction of a percent (span enters the mass model only via spar length).
    # Plot the common MTOW curve once and mark the span-specific c_root limits.
    pts = sorted([r for r in plot_rows if abs(r["b_m"] - b_grid[0]) < 1e-9],
                 key=lambda r: r["S_m2"])
    ax.plot([r["S_m2"] for r in pts], [r["mtow_v_stall_ms"] for r in pts],
            color="0.35", lw=2.0, marker="o", ms=4,
            label="V_stall at MTOW (span-independent at fixed S and m)")

    for color, b in zip(colors, b_grid):
        # Root-chord limits: c_r = 2S/(b(1+lam)) -> S = c_r b (1+lam)/2, lam = 0.5
        for c_r_mm, marker, mfc in ((250.0, "s", "white"), (300.0, "D", "none")):
            s_lim = (c_r_mm / 1000.0) * b * (1.0 + plot_taper) / 2.0
            v_lim = math.sqrt(2.0 * mtow * g / (rho * s_lim * CLMAX_TRIM))
            ax.plot(s_lim, v_lim, marker=marker, ms=8, mfc=mfc, mec=color, mew=1.8,
                    ls="none", zorder=5)
        s_250 = 0.25 * b * (1.0 + plot_taper) / 2.0
        v_250 = math.sqrt(2.0 * mtow * g / (rho * s_250 * CLMAX_TRIM))
        ax.annotate(f"b={b:.1f}", (s_250, v_250), xytext=(0, 9),
                    textcoords="offset points", ha="center", fontsize=7.5, color=color)

    ax.axhline(v_stall_max, color="tab:red", ls="--", lw=1.2,
               label=f"V_stall limit = {v_stall_max} m/s")
    ax.plot([], [], marker="s", ms=8, mfc="white", mec="k", ls="none",
            label="c_root = 250 mm (open square)")
    ax.plot([], [], marker="D", ms=8, mfc="none", mec="k", ls="none",
            label="c_root = 300 mm (open diamond)")
    ax.set_xlabel("Wing area S [m$^2$]")
    ax.set_ylabel("V_stall at MTOW [m/s]")
    ax.set_title("FW-1 Phase A: V_stall vs S, lambda = 0.50, LE sweep 25 deg")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper right")
    fig.text(
        0.01, 0.01,
        "V_stall at MTOW depends only on S; span enters the model only through spar "
        "length, so per-span curves coincide (<0.1 m/s). Span-specific information is "
        "where each span's c_root = 250 / 300 mm limits fall (marker colour = span).",
        fontsize=6.5, color="0.35",
    )
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    png_path = RESULTS_DIR / "phaseA_sizing.png"
    fig.savefig(png_path, dpi=160)
    plt.close(fig)
    print(f"Wrote {png_path}")

    # ---------------------------------------------- VLM on top-5 feasible pts
    # Prefer distinct spans: take the best point of each span first, then fill
    # remaining slots with the next-best overall.
    selected, used_spans = [], set()
    for r in feasible_rows:
        if r["b_m"] not in used_spans:
            selected.append(r)
            used_spans.add(r["b_m"])
        if len(selected) == 5:
            break
    if len(selected) < 5:
        for r in feasible_rows:
            if r not in selected:
                selected.append(r)
            if len(selected) == 5:
                break
    selected = selected[:5]

    airfoil = asb.Airfoil("naca0008")
    vlm_points = []
    for rank, r in enumerate(selected, 1):
        geo = planform(r["b_m"], r["S_m2"], r["taper"], sweep_le)
        res = vlm_case(
            b=r["b_m"],
            area=r["S_m2"],
            taper=r["taper"],
            c_root=geo["c_root_m"],
            c_tip=geo["c_tip_m"],
            sweep_le_deg=sweep_le,
            mac=geo["mac_m"],
            velocity=v_cruise,
            airfoil=airfoil,
        )
        x_np_quarter_mac = geo["x_le_mac_m"] + 0.25 * geo["mac_m"]
        vlm_points.append(dict(
            rank=rank,
            b_m=r["b_m"],
            S_m2=r["S_m2"],
            taper=r["taper"],
            sweep_le_deg=sweep_le,
            c_root_m=geo["c_root_m"],
            c_tip_m=geo["c_tip_m"],
            AR=geo["aspect_ratio"],
            MAC_m=geo["mac_m"],
            y_MAC_m=geo["y_mac_m"],
            x_LE_MAC_m=geo["x_le_mac_m"],
            m_total_kg=r["m_total_kg"],
            mtot_ld_cruise=r["mtot_ld_cruise"],
            mtow_ld_cruise=r["mtow_ld_cruise"],
            **res,
            x_np_quarter_mac_m=x_np_quarter_mac,
            x_np_vs_quarter_mac_mm=1000.0 * (res["x_np_m"] - x_np_quarter_mac),
        ))

    vlm_out = dict(
        description=(
            "Wing-alone VLM of the top-5 feasible Phase A points by cruise L/D at "
            "m_total, preferring distinct spans. Settings validated in "
            "analysis/vlm_validation.py: naca0008 flat-plate sections, zero twist, "
            "spanwise 48 / chordwise 12 panels, wake aligned with the freestream, "
            "xyz_ref = root LE, c_ref = MAC. x_np = x_ref - dCm/dCL * c_ref."
        ),
        solver=f"AeroSandbox {asb.__version__} VortexLatticeMethod",
        velocity_ms=v_cruise,
        alphas_deg=[0.0, 2.0, 4.0],
        settings=dict(
            spanwise_panels=VLM_SPANWISE_PANELS,
            chordwise_panels=VLM_CHORDWISE_PANELS,
            align_trailing_vortices_with_wind=VLM_ALIGN_WAKE,
            airfoil="naca0008",
            twist_deg=0.0,
        ),
        selection="best L/D per distinct span, then next-best overall to reach 5",
        points=vlm_points,
    )
    vlm_path = RESULTS_DIR / "phaseA_vlm_top5.json"
    with open(vlm_path, "w") as f:
        json.dump(vlm_out, f, indent=2)
    print(f"Wrote {vlm_path}")

    # ---------------------------------------------------------- Console recap
    print()
    print(f"Feasible: {len(feasible_rows)} / {len(rows)} points")
    print()
    print("Top feasible points by cruise L/D at m_total:")
    print(f"{'#':>2} {'b':>5} {'S':>5} {'lam':>5} {'AR':>5} {'c_r mm':>7} "
          f"{'m_tot':>6} {'Vs_mtow':>8} {'L/D':>6} {'L/Dmtow':>8} {'end min':>8} "
          f"{'c250':>5}")
    for i, r in enumerate(top25[:10], 1):
        print(f"{i:>2} {r['b_m']:>5.2f} {r['S_m2']:>5.2f} {r['taper']:>5.2f} "
              f"{r['AR']:>5.2f} {r['c_root_mm']:>7.1f} {r['m_total_kg']:>6.3f} "
              f"{r['mtow_v_stall_ms']:>8.2f} {r['mtot_ld_cruise']:>6.2f} "
              f"{r['mtow_ld_cruise']:>8.2f} {r['mtot_endurance_min']:>8.1f} "
              f"{'yes' if r['flag_c_root_250_pref'] else 'no':>5}")
    print()
    print("VLM top-5:")
    print(f"{'#':>2} {'b':>5} {'S':>5} {'lam':>5} {'CLa':>7} {'x_np mm':>9} "
          f"{'%MAC':>6} {'quarter-MAC mm':>15} {'delta mm':>9}")
    for p in vlm_points:
        print(f"{p['rank']:>2} {p['b_m']:>5.2f} {p['S_m2']:>5.2f} {p['taper']:>5.2f} "
              f"{p['CL_alpha_per_rad']:>7.3f} {p['x_np_mm']:>9.1f} "
              f"{p['x_np_pct_mac']:>6.1f} "
              f"{p['x_np_quarter_mac_m'] * 1000:>15.1f} "
              f"{p['x_np_vs_quarter_mac_mm']:>9.1f}")


if __name__ == "__main__":
    main()
