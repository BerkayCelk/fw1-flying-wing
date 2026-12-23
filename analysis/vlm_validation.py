"""
Validate the AeroSandbox 3D vortex-lattice solver before it is used for FW-1 sizing.

Two cases (flat-plate symmetric NACA 0008 sections, zero twist):
  Case 1: rectangular wing, AR = 6, chord 0.2 m, no sweep.
  Case 2: tapered swept wing, span 1.2 m, c_root 0.26 m, taper 0.5, LE sweep 25 deg.

For each case the VLM is run at alpha = 0, 2, 4 deg (V = v_cruise, sea level). The
lift slope CL_alpha [1/rad] and the neutral point are extracted:

    x_np = x_ref - (dCm/dCL) * c_ref

with xyz_ref at the root leading edge (x_ref = 0) and c_ref = MAC of the wing. The
neutral point is therefore reported directly as x measured aft of the root LE.

Analytic references:
  - CL_alpha from the DATCOM / Helmbold formula
        CLa = 2*pi*A / (2 + sqrt(A^2 * (1 + tan^2(Lambda_c/2)) / kappa^2 + 4))
    with kappa = 1 (thin plate), A = b^2/S, and
        tan(Lambda_c/2) = tan(Lambda_LE) - (1 - lambda) / (A * (1 + lambda))
  - Neutral point near the quarter chord of the MAC:
        x_np ~ x_LE,MAC + 0.25 * MAC

Runtime: .venv/bin/python analysis/vlm_validation.py
Outputs:
    analysis/results/vlm_validation.json
"""

import json
import math
from pathlib import Path

import numpy as np
import yaml
import aerosandbox as asb

ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "analysis" / "results"
PARAMS_PATH = ROOT / "params.yaml"

ALPHAS_DEG = [0.0, 2.0, 4.0]
# Mesh used for the headline comparison. The convergence sweep below shows this is
# converged to well under 1 % in CL_alpha and a few mm in x_np.
MAIN_MESH = dict(spanwise_panels=48, chordwise_panels=12)
MESH_SWEEP_SPANWISE = [12, 24, 48]
MESH_SWEEP_CHORDWISE = [6, 12]
# AeroSandbox defaults to wake legs along +x (the geometry axis). Aligning the wake
# with the freestream is the physically consistent choice for an alpha sweep: with the
# default the CL_alpha keeps drifting with mesh refinement, while the aligned wake is
# converged already at 24 spanwise panels and sits closer to the Helmbold reference.
# Both are reported so the choice is auditable.
WAKE_ALIGNED_WITH_WIND = True


def load_params():
    with open(PARAMS_PATH) as f:
        return yaml.safe_load(f)


def mac_and_y_mac(b, c_root, taper):
    """MAC length and spanwise station of the MAC centroid (trapezoidal wing)."""
    lam = taper
    mac = (2.0 / 3.0) * c_root * (1.0 + lam + lam**2) / (1.0 + lam)
    y_mac = (b / 6.0) * (1.0 + 2.0 * lam) / (1.0 + lam)
    return mac, y_mac


def tan_half_chord_sweep(taper, area, b, sweep_le_deg):
    """tan(Lambda_c/2) from LE sweep and taper, constant-taper trapezoid."""
    ar = b**2 / area
    return math.tan(math.radians(sweep_le_deg)) - (1.0 - taper) / (ar * (1.0 + taper))


def helmbold_cl_alpha(ar, tan_lambda_half_chord, kappa=1.0):
    """DATCOM / Helmbold lift-curve slope [1/rad]."""
    return 2.0 * math.pi * ar / (
        2.0 + math.sqrt(ar**2 * (1.0 + tan_lambda_half_chord**2) / kappa**2 + 4.0)
    )


def make_airplane(name, b, c_root, taper, sweep_le_deg, airfoil):
    """Symmetric (half-wing) trapezoidal planform; origin = root LE, x aft."""
    c_tip = taper * c_root
    x_tip = (b / 2.0) * math.tan(math.radians(sweep_le_deg))
    wing = asb.Wing(
        name=name,
        symmetric=True,
        xsecs=[
            asb.WingXSec(xyz_le=[0.0, 0.0, 0.0], chord=c_root, twist=0.0, airfoil=airfoil),
            asb.WingXSec(xyz_le=[x_tip, b / 2.0, 0.0], chord=c_tip, twist=0.0, airfoil=airfoil),
        ],
    )
    area = b * (c_root + c_tip) / 2.0
    mac, y_mac = mac_and_y_mac(b, c_root, taper)
    airplane = asb.Airplane(
        name=name,
        xyz_ref=[0.0, 0.0, 0.0],  # root LE, so x_np comes out relative to root LE
        wings=[wing],
        s_ref=area,
        c_ref=mac,  # reference length = MAC (stated explicitly)
        b_ref=b,
    )
    return airplane, dict(
        span_m=b,
        c_root_m=c_root,
        c_tip_m=c_tip,
        taper=taper,
        sweep_le_deg=sweep_le_deg,
        area_m2=area,
        aspect_ratio=b**2 / area,
        mac_m=mac,
        y_mac_m=y_mac,
        x_le_mac_m=y_mac * math.tan(math.radians(sweep_le_deg)),
    )


def run_case(airplane, velocity, spanwise_panels, chordwise_panels, align_wake=True):
    cl_list, cd_list, cm_list = [], [], []
    for alpha_deg in ALPHAS_DEG:
        op = asb.OperatingPoint(velocity=velocity, alpha=alpha_deg)
        vlm = asb.VortexLatticeMethod(
            airplane=airplane,
            op_point=op,
            xyz_ref=[0.0, 0.0, 0.0],
            spanwise_resolution=spanwise_panels,
            chordwise_resolution=chordwise_panels,
            align_trailing_vortices_with_wind=align_wake,
        )
        res = vlm.run()
        cl_list.append(float(res["CL"]))
        cd_list.append(float(res["CD"]))
        cm_list.append(float(res["Cm"]))

    cl_arr = np.array(cl_list)
    cm_arr = np.array(cm_list)
    alpha_rad = np.radians(np.array(ALPHAS_DEG))

    # Linear regressions (the VLM is linear in alpha, so the fit is exact).
    cl_alpha = float(np.polyfit(alpha_rad, cl_arr, 1)[0])
    dcm_dcl = float(np.polyfit(cl_arr, cm_arr, 1)[0])

    return dict(
        alpha_deg=ALPHAS_DEG,
        CL=cl_arr.tolist(),
        CD=cd_list,
        Cm=cm_arr.tolist(),
        CL_alpha_per_rad=cl_alpha,
        dCm_dCL=dcm_dcl,
    )


def main():
    params = load_params()
    rho = float(params["env"]["rho_kgm3"])
    velocity = float(params["requirements"]["v_cruise_ms"])
    airfoil = asb.Airfoil("naca0008")

    cases = {}

    # ---------------------------------------------------------------- Case 1
    b1, c1, lam1, sweep1 = 0.2 * 6.0, 0.2, 1.0, 0.0
    ap1, geo1 = make_airplane("case1_rectangular", b1, c1, lam1, sweep1, airfoil)
    tan_hc1 = tan_half_chord_sweep(lam1, geo1["area_m2"], b1, sweep1)
    cla_an1 = helmbold_cl_alpha(geo1["aspect_ratio"], tan_hc1)
    xnp_an1 = 0.0 + 0.25 * geo1["mac_m"]  # x_LE,MAC = 0 for untapered unswept
    vlm1 = run_case(
        ap1, velocity, MAIN_MESH["spanwise_panels"], MAIN_MESH["chordwise_panels"],
        align_wake=WAKE_ALIGNED_WITH_WIND,
    )
    xnp_vlm1 = -vlm1["dCm_dCL"] * geo1["mac_m"]  # x_ref = 0

    cases["case1_rectangular"] = dict(
        geometry=geo1,
        analytic=dict(
            CL_alpha_per_rad=cla_an1,
            tan_sweep_half_chord=tan_hc1,
            x_np_m=xnp_an1,
            x_np_pct_mac=100.0 * xnp_an1 / geo1["mac_m"],
        ),
        vlm=dict(
            mesh=MAIN_MESH,
            **vlm1,
            x_np_m=xnp_vlm1,
            x_np_pct_mac=100.0 * xnp_vlm1 / geo1["mac_m"],
        ),
        differences=dict(
            CL_alpha_pct=100.0 * (vlm1["CL_alpha_per_rad"] - cla_an1) / cla_an1,
            x_np_mm=xnp_vlm1 * 1000.0 - xnp_an1 * 1000.0,
            x_np_pct_mac=100.0 * (xnp_vlm1 - xnp_an1) / geo1["mac_m"],
        ),
    )

    # ---------------------------------------------------------------- Case 2
    b2, c_root2, lam2, sweep2 = 1.2, 0.26, 0.5, 25.0
    ap2, geo2 = make_airplane("case2_tapered_swept", b2, c_root2, lam2, sweep2, airfoil)
    tan_hc2 = tan_half_chord_sweep(lam2, geo2["area_m2"], b2, sweep2)
    cla_an2 = helmbold_cl_alpha(geo2["aspect_ratio"], tan_hc2)
    xnp_an2 = geo2["x_le_mac_m"] + 0.25 * geo2["mac_m"]
    vlm2 = run_case(
        ap2, velocity, MAIN_MESH["spanwise_panels"], MAIN_MESH["chordwise_panels"],
        align_wake=WAKE_ALIGNED_WITH_WIND,
    )
    xnp_vlm2 = -vlm2["dCm_dCL"] * geo2["mac_m"]

    cases["case2_tapered_swept"] = dict(
        geometry=geo2,
        analytic=dict(
            CL_alpha_per_rad=cla_an2,
            tan_sweep_half_chord=tan_hc2,
            sweep_half_chord_deg=math.degrees(math.atan(tan_hc2)),
            x_np_m=xnp_an2,
            x_np_pct_mac=100.0 * xnp_an2 / geo2["mac_m"],
        ),
        vlm=dict(
            mesh=MAIN_MESH,
            **vlm2,
            x_np_m=xnp_vlm2,
            x_np_pct_mac=100.0 * xnp_vlm2 / geo2["mac_m"],
        ),
        differences=dict(
            CL_alpha_pct=100.0 * (vlm2["CL_alpha_per_rad"] - cla_an2) / cla_an2,
            x_np_mm=xnp_vlm2 * 1000.0 - xnp_an2 * 1000.0,
            x_np_pct_mac=100.0 * (xnp_vlm2 - xnp_an2) / geo2["mac_m"],
        ),
    )

    # ------------------------------------------------ Mesh convergence, Case 2
    mesh_rows = []
    for n_span in MESH_SWEEP_SPANWISE:
        for n_chord in MESH_SWEEP_CHORDWISE:
            res = run_case(ap2, velocity, n_span, n_chord, align_wake=WAKE_ALIGNED_WITH_WIND)
            xnp = -res["dCm_dCL"] * geo2["mac_m"]
            mesh_rows.append(
                dict(
                    spanwise_panels=n_span,
                    chordwise_panels=n_chord,
                    n_panels=n_span * n_chord,
                    CL_alpha_per_rad=res["CL_alpha_per_rad"],
                    CL_alpha_pct_vs_analytic=100.0 * (res["CL_alpha_per_rad"] - cla_an2) / cla_an2,
                    x_np_m=xnp,
                    x_np_mm=xnp * 1000.0,
                    x_np_pct_mac=100.0 * xnp / geo2["mac_m"],
                    CL_at_alpha_deg=dict(zip([str(a) for a in ALPHAS_DEG], res["CL"])),
                )
            )

    # --------------------------- Sensitivity: default wake (legs along +x)
    sensitivity = {}
    for key, (ap, geo) in {
        "case1_rectangular": (ap1, geo1),
        "case2_tapered_swept": (ap2, geo2),
    }.items():
        alt = run_case(
            ap, velocity, MAIN_MESH["spanwise_panels"], MAIN_MESH["chordwise_panels"],
            align_wake=False,
        )
        alt_xnp = -alt["dCm_dCL"] * geo["mac_m"]
        sensitivity[key] = dict(
            setting="align_trailing_vortices_with_wind=False (AeroSandbox default)",
            CL_alpha_per_rad=alt["CL_alpha_per_rad"],
            x_np_m=alt_xnp,
            x_np_pct_mac=100.0 * alt_xnp / geo["mac_m"],
        )

    # Default-wake mesh drift, case 2 (why the aligned wake was adopted).
    default_wake_sweep = []
    for n_span, n_chord in ((12, 6), (24, 12), (48, 12)):
        alt = run_case(ap2, velocity, n_span, n_chord, align_wake=False)
        alt_xnp = -alt["dCm_dCL"] * geo2["mac_m"]
        default_wake_sweep.append(dict(
            spanwise_panels=n_span,
            chordwise_panels=n_chord,
            CL_alpha_per_rad=alt["CL_alpha_per_rad"],
            x_np_mm=alt_xnp * 1000.0,
            x_np_pct_mac=100.0 * alt_xnp / geo2["mac_m"],
        ))

    out = dict(
        metadata=dict(
            solver=f"AeroSandbox {asb.__version__} VortexLatticeMethod",
            wake_alignment=(
                "align_trailing_vortices_with_wind=True (wake along freestream). "
                "Chosen because the default (+x wake) drifts with mesh refinement at "
                "alpha > 0; sensitivity block records the default-wake results."
            ),
            airfoil="naca0008 (symmetric, zero camber -> flat plate in thin-surface VLM)",
            twist_deg=0.0,
            velocity_ms=velocity,
            rho_kgm3=rho,
            alphas_deg=ALPHAS_DEG,
            reference_length=(
                "c_ref = MAC of the planform; moments taken about xyz_ref = root LE "
                "(x=0), so x_np is aft of the root LE. x_np = x_ref - dCm/dCL * c_ref."
            ),
            main_mesh=MAIN_MESH,
            analytic_cl_alpha=(
                "Helmbold: CLa = 2*pi*A/(2+sqrt(A^2*(1+tan^2(L_c/2))/kappa^2+4)), "
                "kappa=1; tan(L_c/2)=tan(L_LE)-(1-lambda)/(A*(1+lambda))"
            ),
            analytic_x_np="x_LE,MAC + 0.25*MAC (first-order wing-alone estimate)",
        ),
        cases=cases,
        mesh_convergence_case2=mesh_rows,
        sensitivity_default_wake_alignment=sensitivity,
        default_wake_mesh_drift_case2=default_wake_sweep,
    )

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "vlm_validation.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    # ------------------------------------------------------------- Printing
    print(f"VLM validation (AeroSandbox {asb.__version__}), V = {velocity:.2f} m/s, "
          f"rho = {rho:.3f} kg/m3, reference length = MAC")
    print()
    header = (f"{'case':<24} {'AR':>6} {'MAC [m]':>8} {'CLa analytic':>13} "
              f"{'CLa VLM':>9} {'diff %':>8} {'xnp an [mm]':>12} {'xnp VLM [mm]':>13} "
              f"{'diff [mm]':>10} {'xnp an %MAC':>12} {'xnp VLM %MAC':>13}")
    print(header)
    print("-" * len(header))
    for key, case in cases.items():
        g = case["geometry"]
        a = case["analytic"]
        v = case["vlm"]
        d = case["differences"]
        print(f"{key:<24} {g['aspect_ratio']:>6.2f} {g['mac_m']:>8.4f} "
              f"{a['CL_alpha_per_rad']:>13.3f} {v['CL_alpha_per_rad']:>9.3f} "
              f"{d['CL_alpha_pct']:>8.2f} {a['x_np_m'] * 1000:>12.1f} "
              f"{v['x_np_m'] * 1000:>13.1f} {d['x_np_mm']:>10.1f} "
              f"{a['x_np_pct_mac']:>12.1f} {v['x_np_pct_mac']:>13.1f}")
    print()
    print("Mesh convergence, case 2 (tapered swept):")
    print(f"{'span':>5} {'chord':>6} {'panels':>7} {'CLa':>8} {'CLa diff %':>11} "
          f"{'xnp [mm]':>9} {'xnp %MAC':>9}")
    for row in mesh_rows:
        print(f"{row['spanwise_panels']:>5} {row['chordwise_panels']:>6} "
              f"{row['n_panels']:>7} {row['CL_alpha_per_rad']:>8.3f} "
              f"{row['CL_alpha_pct_vs_analytic']:>11.2f} {row['x_np_mm']:>9.1f} "
              f"{row['x_np_pct_mac']:>9.1f}")
    print()
    print("Sensitivity: same main mesh but with the AeroSandbox default wake "
          "(trailing legs along +x):")
    for key, row in sensitivity.items():
        print(f"  {key:<24} CLa = {row['CL_alpha_per_rad']:.3f} 1/rad, "
              f"x_np = {row['x_np_m'] * 1000:.1f} mm ({row['x_np_pct_mac']:.1f} % MAC)")
    print("  Default-wake mesh drift, case 2 (span/chord -> CLa): "
          + ", ".join(f"{r['spanwise_panels']}/{r['chordwise_panels']} -> "
                      f"{r['CL_alpha_per_rad']:.3f}" for r in default_wake_sweep))
    print()
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
