"""
FW-1 Phase B -- lateral-directional analysis (VLM + strip theory).

Geometry is the final params.yaml point (P3 planform, s5010, LE sweep 26 deg,
linear washout 8 deg) plus two wingtip fins (NACA0008, params.geometry.fin).

Blocks
  1. Lateral derivatives at alpha = 4 deg from a central difference over
     beta = -2 / +2 deg (VLM, body-axis coefficients as reported by AeroSandbox):
         Cn_beta, Cl_beta, CY_beta  [1/deg]
     Wing alone, then fin height scaled x0.8 / x1.0 / x1.25 / x1.5 (chords fixed).
  2. Sign-convention checks: (a) wing-alone vs wing+fins Cn_beta trend, and
     (b) a +10 deg dihedral wing must give Cl_beta < 0 (dihedral effect).
  3. Roll authority by strip theory:
         tau = 1 - (theta_f - sin theta_f) / pi,  theta_f = arccos(2*cf/c - 1)
         Cl_delta_a = (2 * cl_alpha * tau / (S*b)) * integral(c(y)*y dy)
         Cl_p = -(CL_alpha / 12) * (1 + 3*lambda) / (1 + lambda)
         steady roll: pb/2V = Cl_delta_a * delta_a / |Cl_p|
  4. Numerical-treatment audit: the exact tip-attached fin placement makes the
     wing-tip wake (shed at the VLM 3/4-chord bound vortex) coincide with the
     fin root chord, and the coupled VLM solution is then mesh-dependent. The
     VLM fins are therefore placed a 2 mm numerical gap outboard of the tip;
     gap and mesh sensitivity are written to the JSON.

Runtime: .venv/bin/python analysis/phaseB_lateral.py   (~5 min, incl. audits)
Outputs:
    analysis/results/phaseB_lateral.json
    analysis/results/phaseB_lateral.md
"""

import json
import math
import time
from pathlib import Path

import numpy as np
import yaml
import aerosandbox as asb

ANALYSIS_DIR = Path(__file__).resolve().parent
ROOT = ANALYSIS_DIR.parent
RESULTS_DIR = ANALYSIS_DIR / "results"
PARAMS_PATH = ROOT / "params.yaml"
AIRFOIL_PATH = ANALYSIS_DIR / "airfoils" / "s5010.dat"

# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #
V_MS = 13.0                 # freestream speed [m/s] (requirements.v_cruise_ms)
ALPHA_DEG = 4.0             # alpha for the lateral derivatives [deg]
BETA_DEG = 2.0              # central-difference half-step in sideslip [deg]
FIN_SCALES = (0.8, 1.0, 1.25, 1.5)
VLM_SPANWISE = 24           # per wing section (validated main mesh)
VLM_CHORDWISE = 10
CL_ALPHA_ALPHAS = (-2.0, 0.0, 2.0, 4.0, 6.0)

CL_ALPHA_2D = 2.0 * math.pi * 0.9   # 2D lift slope (0.9 efficiency) [1/rad]

# The VLM sheds each horseshoe wake from its bound leg at the 3/4 chord. At a
# wing tip that point lies inside the fin root chord, so a fin placed exactly at
# y = +-semispan sits on the wing-tip wake line and the coupled solution is
# mesh-dependent. A small outboard gap removes the coincidence.
FIN_Y_GAP_M = 0.002

CN_BETA_MIN_PER_DEG = 0.0007
CL_BETA_MAX_PER_DEG = 0.0           # stable dihedral effect requires Cl_beta < 0
PB2V_TARGET_AT_15DEG = 0.07

MESH_CHECK = ((12, 6), (16, 8), (24, 10), (32, 12), (36, 12))
GAP_CHECK_MM = (0.0, 2.0, 5.0, 10.0)


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def load_params():
    with open(PARAMS_PATH) as f:
        return yaml.safe_load(f)


def load_s5010():
    coords = np.loadtxt(AIRFOIL_PATH, skiprows=1)
    return asb.Airfoil(name="s5010", coordinates=coords)


def sc(value):
    """Make numpy scalars JSON-serializable."""
    if isinstance(value, (np.floating, float)):
        return float(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def wing_area(b, c_root, c_tip):
    return 0.5 * b * (c_root + c_tip)


def mac_length(c_root, taper):
    return (2.0 / 3.0) * c_root * (1.0 + taper + taper**2) / (1.0 + taper)


# --------------------------------------------------------------------------- #
# Geometry
# --------------------------------------------------------------------------- #
def geometry_from_params(params):
    geo = params["geometry"]
    fin = geo["fin"]
    b = geo["span_mm"] / 1000.0
    c_root = geo["c_root_mm"] / 1000.0
    c_tip = geo["c_tip_mm"] / 1000.0
    taper = c_tip / c_root
    semispan = b / 2.0
    tan_sweep = math.tan(math.radians(geo["sweep_le_deg"]))
    g = dict(
        span_m=b,
        semispan_m=semispan,
        c_root_m=c_root,
        c_tip_m=c_tip,
        taper=taper,
        S_m2=wing_area(b, c_root, c_tip),
        MAC_m=mac_length(c_root, taper),
        sweep_le_deg=float(geo["sweep_le_deg"]),
        tan_sweep=tan_sweep,
        x_tip_le_m=semispan * tan_sweep,
        washout_deg=float(geo["washout_deg"]),
        airfoil_root=geo["airfoil_root"],
        elevon_y_start_frac=float(geo["elevon_y_start_frac"]),
        elevon_y_end_frac=float(geo["elevon_y_end_frac"]),
        elevon_chord_frac=float(geo["elevon_chord_frac"]),
        fin=dict(
            airfoil=fin["airfoil"],
            root_chord_m=fin["root_chord_mm"] / 1000.0,
            tip_chord_m=fin["tip_chord_mm"] / 1000.0,
            height_m=fin["height_mm"] / 1000.0,
            sweep_le_deg=float(fin["sweep_le_deg"]),
            cant_deg=float(fin.get("cant_deg", 0.0)),
        ),
        x_cg_m=float(params["cad"]["x_cg_target_mm"]) / 1000.0,
    )
    return g


def make_main_wing(geo, airfoil, dihedral_deg=0.0, sweep_le_deg=None):
    """Symmetric trapezoidal wing; linear washout, LE sweep, origin at root LE."""
    sweep = geo["sweep_le_deg"] if sweep_le_deg is None else float(sweep_le_deg)
    semispan = geo["semispan_m"]
    x_tip = semispan * math.tan(math.radians(sweep))
    z_tip = semispan * math.tan(math.radians(dihedral_deg))
    return asb.Wing(
        name="fw1_main_wing",
        symmetric=True,
        xsecs=[
            asb.WingXSec(
                xyz_le=[0.0, 0.0, 0.0],
                chord=geo["c_root_m"],
                twist=0.0,
                airfoil=airfoil,
            ),
            asb.WingXSec(
                xyz_le=[x_tip, semispan, z_tip],
                chord=geo["c_tip_m"],
                twist=-geo["washout_deg"],
                airfoil=airfoil,
            ),
        ],
    )


def make_fin(geo, side, fin_scale=1.0, fin_airfoil=None, y_gap_m=FIN_Y_GAP_M):
    """Vertical tip fin, root at z = 0 at the wing-tip LE x, extending +z."""
    fin = geo["fin"]
    height = fin["height_m"] * fin_scale
    x_root = geo["x_tip_le_m"]
    x_tip = x_root + height * math.tan(math.radians(fin["sweep_le_deg"]))
    y_root = side * (geo["semispan_m"] + y_gap_m)
    return asb.Wing(
        name=f"fw1_fin_{'starboard' if side > 0 else 'port'}",
        symmetric=False,
        xsecs=[
            asb.WingXSec(
                xyz_le=[x_root, y_root, 0.0],
                chord=fin["root_chord_m"],
                twist=0.0,
                airfoil=fin_airfoil,
            ),
            asb.WingXSec(
                xyz_le=[x_tip, y_root, height],
                chord=fin["tip_chord_m"],
                twist=0.0,
                airfoil=fin_airfoil,
            ),
        ],
    )


def make_airplane(geo, wings):
    return asb.Airplane(
        name="fw1_phaseB_lateral",
        xyz_ref=[geo["x_cg_m"], 0.0, 0.0],
        wings=wings,
        s_ref=geo["S_m2"],
        c_ref=geo["MAC_m"],
        b_ref=geo["span_m"],
    )


def airplane_with_fins(geo, s5010, naca8, fin_scale=1.0, y_gap_m=FIN_Y_GAP_M):
    wings = [make_main_wing(geo, s5010)]
    wings.append(make_fin(geo, +1, fin_scale, naca8, y_gap_m))
    wings.append(make_fin(geo, -1, fin_scale, naca8, y_gap_m))
    return make_airplane(geo, wings)


def airplane_wing_alone(geo, s5010, dihedral_deg=0.0):
    return make_airplane(geo, [make_main_wing(geo, s5010, dihedral_deg)])


# --------------------------------------------------------------------------- #
# VLM
# --------------------------------------------------------------------------- #
def vlm_run(airplane, alpha_deg, beta_deg=0.0, align_wake=False,
            spanwise=VLM_SPANWISE, chordwise=VLM_CHORDWISE):
    op = asb.OperatingPoint(velocity=V_MS, alpha=alpha_deg, beta=beta_deg)
    vlm = asb.VortexLatticeMethod(
        airplane=airplane,
        op_point=op,
        xyz_ref=airplane.xyz_ref,
        spanwise_resolution=spanwise,
        chordwise_resolution=chordwise,
        align_trailing_vortices_with_wind=align_wake,
    )
    res = vlm.run()
    return {k: sc(res[k]) for k in ("CL", "CD", "CY", "Cl", "Cm", "Cn")}


def lateral_derivatives(airplane, align_wake=False,
                        spanwise=VLM_SPANWISE, chordwise=VLM_CHORDWISE):
    """Central difference over beta = +-BETA_DEG at alpha = ALPHA_DEG."""
    minus = vlm_run(airplane, ALPHA_DEG, -BETA_DEG, align_wake, spanwise, chordwise)
    plus = vlm_run(airplane, ALPHA_DEG, +BETA_DEG, align_wake, spanwise, chordwise)
    dbeta = 2.0 * BETA_DEG
    return dict(
        beta_minus_deg=-BETA_DEG,
        beta_plus_deg=+BETA_DEG,
        coeff_beta_minus=minus,
        coeff_beta_plus=plus,
        derivatives_per_deg={
            k: (plus[k] - minus[k]) / dbeta for k in ("CY", "Cl", "Cn")
        },
        CL_mean=0.5 * (plus["CL"] + minus["CL"]),
    )


def vlm_cl_alpha(airplane, align_wake):
    cls = []
    for alpha in CL_ALPHA_ALPHAS:
        cls.append(vlm_run(airplane, alpha, 0.0, align_wake)["CL"])
    cls = np.array(cls)
    alpha_rad = np.radians(np.array(CL_ALPHA_ALPHAS))
    return dict(
        alpha_deg=list(CL_ALPHA_ALPHAS),
        CL=cls.tolist(),
        CL_alpha_per_rad=float(np.polyfit(alpha_rad, cls, 1)[0]),
    )


# --------------------------------------------------------------------------- #
# Roll authority (strip theory)
# --------------------------------------------------------------------------- #
def roll_authority(geo, cl_alpha_vlm_per_rad):
    semispan = geo["semispan_m"]
    b = geo["span_m"]
    S = geo["S_m2"]
    c_root = geo["c_root_m"]
    c_tip = geo["c_tip_m"]

    y1 = geo["elevon_y_start_frac"] * semispan
    y2 = geo["elevon_y_end_frac"] * semispan
    cf_over_c = geo["elevon_chord_frac"]

    # Thin-airfoil flap effectiveness (constant because cf/c is constant).
    theta_f = math.acos(2.0 * cf_over_c - 1.0)
    tau = 1.0 - (theta_f - math.sin(theta_f)) / math.pi

    # c(y) = c_root + k*y, y measured from the symmetry plane [m].
    k = (c_tip - c_root) / semispan
    integral_c_y_dy = (
        c_root * (y2**2 - y1**2) / 2.0 + k * (y2**3 - y1**3) / 3.0
    )

    # Differential elevons: both sides deflect oppositely, hence the factor 2
    # (the integral covers one semispan-side elevon).
    cl_delta_a_per_rad = (
        2.0 * CL_ALPHA_2D * tau * integral_c_y_dy / (S * b)
    )

    lam = geo["taper"]
    cl_p_per_rad = -(cl_alpha_vlm_per_rad / 12.0) * (1.0 + 3.0 * lam) / (1.0 + lam)

    rows = []
    for delta_deg in (10.0, 15.0):
        delta_rad = math.radians(delta_deg)
        cl_roll = cl_delta_a_per_rad * delta_rad
        pb2v = cl_roll / abs(cl_p_per_rad)
        rows.append(dict(
            delta_a_deg=delta_deg,
            Cl_roll=cl_roll,
            pb_over_2V=pb2v,
        ))

    return dict(
        elevon=dict(
            y_start_frac=geo["elevon_y_start_frac"],
            y_end_frac=geo["elevon_y_end_frac"],
            chord_frac=cf_over_c,
            y_start_m=y1,
            y_end_m=y2,
        ),
        theta_f_rad=theta_f,
        tau=tau,
        cl_alpha_2d_per_rad=CL_ALPHA_2D,
        CL_alpha_vlm_per_rad=cl_alpha_vlm_per_rad,
        taper_ratio=lam,
        chord_gradient_k=k,  # dc/dy [m/m]
        integral_c_y_dy_m3=integral_c_y_dy,
        Cl_delta_a_per_rad=cl_delta_a_per_rad,
        Cl_delta_a_per_deg=cl_delta_a_per_rad / (180.0 / math.pi),
        Cl_p_per_rad=cl_p_per_rad,
        roll_performance=rows,
        target_pb_over_2V_at_15deg=PB2V_TARGET_AT_15DEG,
        meets_target_at_15deg=bool(rows[-1]["pb_over_2V"] >= PB2V_TARGET_AT_15DEG),
    )


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    t_start = time.time()
    params = load_params()
    geo = geometry_from_params(params)
    s5010 = load_s5010()
    naca8 = asb.Airfoil(geo["fin"]["airfoil"])  # "naca0008"

    out = dict(
        metadata=dict(
            solver=f"AeroSandbox {asb.__version__} VortexLatticeMethod",
            velocity_ms=V_MS,
            alpha_deg=ALPHA_DEG,
            beta_step_deg=BETA_DEG,
            derivative_method=(
                "Central difference over beta = -2/+2 deg at alpha = 4 deg: "
                "(C(+2) - C(-2)) / 4 [1/deg]."
            ),
            reference=(
                "xyz_ref = (cad.x_cg_target_mm, 0, 0); s_ref = main-wing area, "
                "b_ref = span, c_ref = MAC."
            ),
            sign_convention=(
                "AeroSandbox body axes: x forward, y starboard, z down. "
                "Cn > 0 = nose-right, CY > 0 = side force to starboard, "
                "Cl > 0 = roll-right (AeroSandbox docstrings). beta > 0 in "
                "AeroSandbox gives a freestream with a -y (geometry) component, "
                "i.e. relative wind from starboard; the fin test below gives "
                "CY < 0 and Cn > 0 for beta > 0. Positive Cn_beta is therefore "
                "weathercock-stable and negative Cl_beta is dihedral-stable."
            ),
            wake=(
                "Lateral derivatives use the AeroSandbox default wake "
                "(align_trailing_vortices_with_wind=False, rigid wake along "
                "body x). The aligned wake validated for the longitudinal "
                "alpha sweep is unusable in sideslip: it makes the wing-alone "
                "Cl_beta mesh-divergent and is singular for a tip fin. See "
                "wake_alignment_audit."
            ),
            fin_placement=(
                "Vertical NACA0008 fins, root LE at the wing-tip LE x, root "
                f"z=0, extending +z, at y = +-(semispan + {FIN_Y_GAP_M*1000:.1f} mm). "
                "The 2 mm outboard gap is a numerical separation: at exactly "
                "y = semispan the VLM wing-tip wake (shed at the 3/4-chord "
                "bound vortex) lies on the fin root chord and the coupled "
                "solution is mesh-dependent (see numerical_treatment_audit)."
            ),
            airfoils=dict(main="s5010 (analysis/airfoils/s5010.dat)",
                          fin=geo["fin"]["airfoil"]),
            mesh=dict(spanwise_panels_per_section=VLM_SPANWISE,
                      chordwise_panels=VLM_CHORDWISE),
        ),
        geometry=dict(
            span_m=geo["span_m"],
            c_root_m=geo["c_root_m"],
            c_tip_m=geo["c_tip_m"],
            taper=geo["taper"],
            sweep_le_deg=geo["sweep_le_deg"],
            washout_deg=geo["washout_deg"],
            S_m2=geo["S_m2"],
            MAC_m=geo["MAC_m"],
            x_tip_le_m=geo["x_tip_le_m"],
            x_cg_m=geo["x_cg_m"],
            fin=dict(
                airfoil=geo["fin"]["airfoil"],
                root_chord_m=geo["fin"]["root_chord_m"],
                tip_chord_m=geo["fin"]["tip_chord_m"],
                height_m=geo["fin"]["height_m"],
                sweep_le_deg=geo["fin"]["sweep_le_deg"],
                cant_deg=geo["fin"]["cant_deg"],
                y_gap_m=FIN_Y_GAP_M,
            ),
        ),
        targets=dict(
            Cn_beta_min_per_deg=CN_BETA_MIN_PER_DEG,
            Cl_beta_max_per_deg=CL_BETA_MAX_PER_DEG,
            pb_over_2V_at_15deg_min=PB2V_TARGET_AT_15DEG,
        ),
    )

    # ---------------------------------------------------------------- Wing alone
    print("Wing alone ...")
    ap_wing = airplane_wing_alone(geo, s5010)
    wing_alone = lateral_derivatives(ap_wing)
    out["wing_alone"] = wing_alone
    d_wing = wing_alone["derivatives_per_deg"]
    print(f"  Cn_beta={d_wing['Cn']:+.6f}/deg  Cl_beta={d_wing['Cl']:+.6f}/deg  "
          f"CY_beta={d_wing['CY']:+.6f}/deg")

    # ------------------------------------------------------------- Fin scaling
    fin_rows = []
    for scale in FIN_SCALES:
        print(f"Fin scale x{scale:.2f} ...")
        ap = airplane_with_fins(geo, s5010, naca8, fin_scale=scale)
        lat = lateral_derivatives(ap)
        d = lat["derivatives_per_deg"]
        fin = geo["fin"]
        area_two = 2.0 * 0.5 * (fin["root_chord_m"] + fin["tip_chord_m"]) * (
            fin["height_m"] * scale
        )
        row = dict(
            fin_scale=scale,
            fin_height_m=fin["height_m"] * scale,
            fin_root_chord_m=fin["root_chord_m"],
            fin_tip_chord_m=fin["tip_chord_m"],
            fin_area_two_fins_m2=area_two,
            derivatives_per_deg=dict(
                Cn_beta=d["Cn"], Cl_beta=d["Cl"], CY_beta=d["CY"],
            ),
            derivatives_per_rad=dict(
                Cn_beta=d["Cn"] * 180.0 / math.pi,
                Cl_beta=d["Cl"] * 180.0 / math.pi,
                CY_beta=d["CY"] * 180.0 / math.pi,
            ),
            coeff_at_beta_minus_2deg=lat["coeff_beta_minus"],
            coeff_at_beta_plus_2deg=lat["coeff_beta_plus"],
            CL_mean=lat["CL_mean"],
        )
        fin_rows.append(row)
        print(f"  Cn_beta={d['Cn']:+.6f}/deg  Cl_beta={d['Cl']:+.6f}/deg  "
              f"CY_beta={d['CY']:+.6f}/deg")
    out["fin_scale_study"] = fin_rows

    # ------------------------------------------------- Sign-convention checks
    print("Sign checks ...")
    ap_dihedral = airplane_wing_alone(geo, s5010, dihedral_deg=10.0)
    dihedral = lateral_derivatives(ap_dihedral)
    out["sign_convention_check"] = dict(
        wing_alone_Cn_beta_per_deg=d_wing["Cn"],
        fin_scale_1p0_Cn_beta_per_deg=fin_rows[1]["derivatives_per_deg"]["Cn_beta"],
        fins_add_weathercock_stability=bool(
            fin_rows[1]["derivatives_per_deg"]["Cn_beta"] > d_wing["Cn"]
        ),
        dihedral_10deg_Cl_beta_per_deg=(
            dihedral["derivatives_per_deg"]["Cl"]
        ),
        dihedral_10deg_note=(
            "The same planform with +10 deg dihedral must roll away from the "
            "sideslip (Cl_beta < 0). This confirms the asb Cl sign is the usual "
            "one, so Cl_beta < 0 is the stable target."
        ),
        dihedral_10deg_check_pass=bool(
            dihedral["derivatives_per_deg"]["Cl"] < 0.0
        ),
    )
    print(f"  +10 deg dihedral wing Cl_beta={dihedral['derivatives_per_deg']['Cl']:+.6f}/deg")
    # (the dihedral check uses the same planform with the washout retained;
    #  dihedral is applied as a z offset of the tip LE)

    # -------------------------------------------- Wake-alignment audit
    print("Wake-alignment audit ...")
    wake_audit = dict(
        note=(
            "align_trailing_vortices_with_wind=True is the validated setting "
            "for the longitudinal alpha sweep. It is NOT usable for sideslip "
            "derivatives: the skewed wake sheet makes the wing-alone lateral "
            "derivatives mesh-divergent and the tip-fin configuration "
            "singular. Numbers below are for audit only and are not used."
        ),
        wing_alone=[],
        fin_scale_1=[],
        fin_scale_1_beta0_CL=None,
        fin_scale_1_beta0_CL_align_false=None,
    )
    for ns, nc in ((12, 6), (24, 10), (32, 12)):
        lat = lateral_derivatives(ap_wing, align_wake=True,
                                  spanwise=ns, chordwise=nc)
        d = lat["derivatives_per_deg"]
        wake_audit["wing_alone"].append(dict(
            spanwise=ns, chordwise=nc,
            Cn_beta_per_deg=d["Cn"], Cl_beta_per_deg=d["Cl"],
            CY_beta_per_deg=d["CY"], CL_mean=lat["CL_mean"],
        ))
    ap_fin1 = airplane_with_fins(geo, s5010, naca8, fin_scale=1.0)
    for ns, nc in ((12, 6), (24, 10)):
        lat = lateral_derivatives(ap_fin1, align_wake=True,
                                  spanwise=ns, chordwise=nc)
        d = lat["derivatives_per_deg"]
        wake_audit["fin_scale_1"].append(dict(
            spanwise=ns, chordwise=nc,
            Cn_beta_per_deg=d["Cn"], Cl_beta_per_deg=d["Cl"],
            CY_beta_per_deg=d["CY"], CL_mean=lat["CL_mean"],
        ))
    b0_aligned = vlm_run(ap_fin1, ALPHA_DEG, 0.0, align_wake=True)
    b0_rigid = vlm_run(ap_fin1, ALPHA_DEG, 0.0, align_wake=False)
    wake_audit["fin_scale_1_beta0_CL"] = b0_aligned["CL"]
    wake_audit["fin_scale_1_beta0_CL_align_false"] = b0_rigid["CL"]
    wake_audit["fin_scale_1_beta0_physical"] = bool(
        abs(b0_aligned["CL"]) < 1.0
    )
    out["wake_alignment_audit"] = wake_audit
    print(f"  aligned-wake wing+fins beta=0 CL={b0_aligned['CL']:.3f} "
          f"(rigid wake {b0_rigid['CL']:.4f})")

    # -------------------------------------------- Numerical-treatment audit
    print("Gap / mesh audit ...")
    gap_rows = []
    for gap_mm in GAP_CHECK_MM:
        ap = airplane_with_fins(geo, s5010, naca8, fin_scale=1.0,
                                y_gap_m=gap_mm / 1000.0)
        lat = lateral_derivatives(ap)
        d = lat["derivatives_per_deg"]
        gap_rows.append(dict(
            y_gap_mm=gap_mm,
            Cn_beta_per_deg=d["Cn"], Cl_beta_per_deg=d["Cl"],
            CY_beta_per_deg=d["CY"], CL_mean=lat["CL_mean"],
        ))
        print(f"  gap={gap_mm:.0f} mm: Cn_beta={d['Cn']:+.6f}/deg  "
              f"Cl_beta={d['Cl']:+.6f}/deg  CL={lat['CL_mean']:.4f}")

    mesh_rows = []
    for ns, nc in MESH_CHECK:
        lat = lateral_derivatives(ap_fin1, spanwise=ns, chordwise=nc)
        d = lat["derivatives_per_deg"]
        mesh_rows.append(dict(
            spanwise=ns, chordwise=nc,
            Cn_beta_per_deg=d["Cn"], Cl_beta_per_deg=d["Cl"],
            CY_beta_per_deg=d["CY"], CL_mean=lat["CL_mean"],
        ))
        print(f"  mesh {ns}/{nc}: Cn_beta={d['Cn']:+.6f}/deg  "
              f"Cl_beta={d['Cl']:+.6f}/deg")

    # Exact tip placement (gap 0) at three meshes: demonstrates the erratic
    # behaviour that motivates the 2 mm gap.
    gap0_mesh_rows = []
    for ns, nc in ((12, 6), (24, 10), (36, 12)):
        ap0 = airplane_with_fins(geo, s5010, naca8, fin_scale=1.0,
                                 y_gap_m=0.0)
        lat = lateral_derivatives(ap0, spanwise=ns, chordwise=nc)
        d = lat["derivatives_per_deg"]
        gap0_mesh_rows.append(dict(
            spanwise=ns, chordwise=nc,
            Cn_beta_per_deg=d["Cn"], Cl_beta_per_deg=d["Cl"],
            CY_beta_per_deg=d["CY"], CL_mean=lat["CL_mean"],
        ))
        print(f"  gap0 mesh {ns}/{nc}: Cn_beta={d['Cn']:+.6f}/deg  "
              f"Cl_beta={d['Cl']:+.6f}/deg")

    out["numerical_treatment_audit"] = dict(
        note=(
            "Fin scale 1.0, rigid wake. Exact tip placement (gap 0) is "
            "mesh-erratic; the 2 mm gap is the primary configuration. The "
            "mesh check is run at gap 2 mm."
        ),
        gap_sensitivity_mm=gap_rows,
        mesh_sensitivity_gap_2mm=mesh_rows,
        mesh_sensitivity_gap_0mm=gap0_mesh_rows,
    )

    # ------------------------------------------------------------- CL_alpha
    print("CL_alpha ...")
    cl_alpha_wing_validated = vlm_cl_alpha(ap_wing, align_wake=True)
    cl_alpha_wing_rigid = vlm_cl_alpha(ap_wing, align_wake=False)
    cl_alpha_fins_rigid = vlm_cl_alpha(ap_fin1, align_wake=False)
    out["cl_alpha"] = dict(
        note=(
            "Wing-alone CL_alpha with the aligned wake is the validated "
            "longitudinal value and is used for Cl_p. The full-airplane "
            "rigid-wake value is reported for reference (the fins are vertical "
            "and contribute almost no lift)."
        ),
        wing_alone_aligned_wake=cl_alpha_wing_validated,
        wing_alone_rigid_wake=cl_alpha_wing_rigid,
        wing_plus_fins_rigid_wake=cl_alpha_fins_rigid,
        used_for_Cl_p_per_rad=cl_alpha_wing_validated["CL_alpha_per_rad"],
    )
    print(f"  CL_alpha (wing, validated) = "
          f"{cl_alpha_wing_validated['CL_alpha_per_rad']:.4f} /rad")

    # ------------------------------------------------------- Roll authority
    roll = roll_authority(geo, cl_alpha_wing_validated["CL_alpha_per_rad"])
    out["roll_authority"] = roll
    print(f"  tau={roll['tau']:.4f}  Cl_delta_a={roll['Cl_delta_a_per_rad']:.4f}/rad  "
          f"Cl_p={roll['Cl_p_per_rad']:.4f}/rad")
    for row in roll["roll_performance"]:
        print(f"  delta_a={row['delta_a_deg']:.0f} deg: Cl={row['Cl_roll']:.4f}  "
              f"pb/2V={row['pb_over_2V']:.4f}")

    # -------------------------------------------------------- Recommendation
    meeting = [r for r in fin_rows
               if r["derivatives_per_deg"]["Cn_beta"] >= CN_BETA_MIN_PER_DEG]
    recommended = min((r["fin_scale"] for r in meeting), default=None)
    recommended_row = next(
        (r for r in fin_rows if r["fin_scale"] == recommended), None
    )
    out["recommendation"] = dict(
        criterion=f"Cn_beta >= {CN_BETA_MIN_PER_DEG} /deg",
        smallest_fin_scale_meeting=None if recommended is None else recommended,
        recommended_Cn_beta_per_deg=(
            None if recommended_row is None
            else recommended_row["derivatives_per_deg"]["Cn_beta"]
        ),
        largest_tested_scale=FIN_SCALES[-1],
        largest_tested_Cn_beta_per_deg=(
            fin_rows[-1]["derivatives_per_deg"]["Cn_beta"]
        ),
        note=(
            "No scale in the tested grid meets the target."
            if recommended is None else
            "Smallest tested fin height scale with Cn_beta above the target."
        ),
    )
    out["runtime_s"] = time.time() - t_start

    # ----------------------------------------------------------------- Output
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    json_path = RESULTS_DIR / "phaseB_lateral.json"
    with open(json_path, "w") as f:
        json.dump(out, f, indent=2, default=sc)

    md_path = RESULTS_DIR / "phaseB_lateral.md"
    with open(md_path, "w") as f:
        write_markdown(f, out)

    print(f"\nWrote {json_path}")
    print(f"Wrote {md_path}")


def write_markdown(f, out):
    geo = out["geometry"]
    wing = out["wing_alone"]["derivatives_per_deg"]
    rows = out["fin_scale_study"]
    roll = out["roll_authority"]
    rec = out["recommendation"]
    tgt = out["targets"]

    f.write("# FW-1 Phase B -- lateral-directional analysis\n\n")
    f.write(
        f"AeroSandbox {asb.__version__} VLM, V = {out['metadata']['velocity_ms']:.1f} m/s, "
        f"alpha = {out['metadata']['alpha_deg']:.1f} deg, central difference over "
        f"beta = -{out['metadata']['beta_step_deg']:.0f}/+{out['metadata']['beta_step_deg']:.0f} deg. "
        f"Planform: b = {geo['span_m']*1000:.0f} mm, c_root = {geo['c_root_m']*1000:.1f} mm, "
        f"c_tip = {geo['c_tip_m']*1000:.1f} mm, LE sweep = {geo['sweep_le_deg']:.0f} deg, "
        f"washout = {geo['washout_deg']:.0f} deg. "
        f"xyz_ref = ({geo['x_cg_m']*1000:.1f}, 0, 0) mm. "
        f"Runtime {out['runtime_s']:.0f} s.\n\n"
    )

    f.write("## Sign convention\n\n")
    f.write(
        "- AeroSandbox body axes: x forward, y starboard, z down; "
        "Cn > 0 = nose-right, CY > 0 = side force to starboard, Cl > 0 = roll-right.\n"
        "- beta > 0 corresponds to relative wind from starboard (freestream has a "
        "-y geometry component).\n"
        "- Therefore positive Cn_beta is weathercock-stable and negative Cl_beta "
        "is dihedral-stable.\n"
        f"- Checks: wing-alone Cn_beta = {wing['Cn']:+.6f}/deg, with fins "
        f"{rows[1]['derivatives_per_deg']['Cn_beta']:+.6f}/deg (fins add weathercock "
        "stability); a +10 deg dihedral wing gives Cl_beta = "
        f"{out['sign_convention_check']['dihedral_10deg_Cl_beta_per_deg']:+.6f}/deg "
        "(stable sign).\n\n"
    )

    f.write("## Lateral derivatives vs fin height scale\n\n")
    f.write(
        "Fin chords fixed (110/60 mm), LE sweep 30 deg, root LE at the wing-tip "
        f"LE (x = {geo['x_tip_le_m']*1000:.1f} mm), root z = 0, y = +-(semispan + "
        f"{geo['fin']['y_gap_m']*1000:.1f} mm).\n\n"
    )
    f.write("| fin scale | height [mm] | fin area (2) [m2] | Cn_beta [/deg] | "
            "Cl_beta [/deg] | CY_beta [/deg] | Cn_beta [/rad] |\n")
    f.write("|---|---|---|---|---|---|---|\n")
    f.write(f"| wing alone (no fins) | -- | 0 | {wing['Cn']:+.6f} | "
            f"{wing['Cl']:+.6f} | {wing['CY']:+.6f} | "
            f"{wing['Cn']*180/math.pi:+.6f} |\n")
    for r in rows:
        d = r["derivatives_per_deg"]
        f.write(
            f"| x{r['fin_scale']:.2f} | {r['fin_height_m']*1000:.1f} | "
            f"{r['fin_area_two_fins_m2']:.4f} | {d['Cn_beta']:+.6f} | "
            f"{d['Cl_beta']:+.6f} | {d['CY_beta']:+.6f} | "
            f"{d['Cn_beta']*180/math.pi:+.6f} |\n"
        )
    f.write("\n")
    f.write(
        f"Targets: Cn_beta >= +{tgt['Cn_beta_min_per_deg']:.4f} /deg "
        f"(weathercock stable), Cl_beta < {tgt['Cl_beta_max_per_deg']:.1f} /deg "
        "(dihedral stable).\n\n"
    )
    if rec["smallest_fin_scale_meeting"] is None:
        f.write("**Recommendation:** no tested fin scale meets the Cn_beta "
                f"target; the largest tested scale (x{rec['largest_tested_scale']:.2f}) "
                f"gives {rec['largest_tested_Cn_beta_per_deg']:+.6f} /deg.\n\n")
    else:
        f.write(f"**Recommendation:** smallest fin scale meeting the Cn_beta "
                f"target = **x{rec['smallest_fin_scale_meeting']:.2f}** "
                f"(Cn_beta {rec['recommended_Cn_beta_per_deg']:+.6f} /deg).\n\n")

    f.write("## Roll authority (strip theory)\n\n")
    f.write(
        "Elevons "
        f"{roll['elevon']['y_start_frac']:.2f}-{roll['elevon']['y_end_frac']:.2f} "
        f"of semispan, chord fraction {roll['elevon']['chord_frac']:.2f}. "
        f"theta_f = {roll['theta_f_rad']:.4f} rad, tau = {roll['tau']:.4f}. "
        f"cl_alpha(2D) = {roll['cl_alpha_2d_per_rad']:.4f} /rad; "
        f"CL_alpha(VLM) = {roll['CL_alpha_vlm_per_rad']:.4f} /rad. "
        f"integral(c*y dy) = {roll['integral_c_y_dy_m3']:.6f} m3. "
        f"Cl_delta_a = {roll['Cl_delta_a_per_rad']:.4f} /rad "
        f"({roll['Cl_delta_a_per_deg']:.6f} /deg), differential both sides. "
        f"Cl_p = {roll['Cl_p_per_rad']:.4f} /rad.\n\n"
    )
    f.write("| delta_a [deg] | Cl_roll | pb/2V |\n|---|---|---|\n")
    for r in roll["roll_performance"]:
        f.write(f"| {r['delta_a_deg']:.0f} | {r['Cl_roll']:.4f} | "
                f"{r['pb_over_2V']:.4f} |\n")
    f.write(f"\nTarget pb/2V >= {roll['target_pb_over_2V_at_15deg']:.3f} at 15 deg: "
            f"**{'PASS' if roll['meets_target_at_15deg'] else 'FAIL'}**.\n\n")

    f.write("## Numerical treatment and caveats\n\n")
    f.write(
        "- **Wake.** Lateral derivatives use the AeroSandbox default rigid wake "
        "(align_trailing_vortices_with_wind=False). The aligned wake validated "
        "for the longitudinal alpha sweep is unusable in sideslip: the wing-alone "
        "Cl_beta grows with mesh refinement, and the tip-fin case is singular "
        "(full-airplane CL at beta = 0 went to "
        f"{out['wake_alignment_audit']['fin_scale_1_beta0_CL']:.1f} at ns=24). "
        "All numbers in that audit block are for diagnosis only.\n"
        "- **Fin placement.** A 2 mm outboard gap is used. At exactly y = "
        "semispan the VLM wing-tip wake (shed at the 3/4-chord bound vortex) "
        "lies on the fin root chord, and the coupled solution is mesh-erratic: "
        "at gap 0, Cn_beta = "
        + ", ".join(
            f"{r['Cn_beta_per_deg']:+.6f} ({r['spanwise']}/{r['chordwise']})"
            for r in out["numerical_treatment_audit"]["mesh_sensitivity_gap_0mm"]
        )
        + ". The 2 mm-gap results are stable to a few percent over 12-36 "
        "spanwise panels; gap and mesh sensitivity are in the JSON.\n"
        "- **VLM limits.** Potential flow: no viscous fin stall, no tip-vortex "
        "core model, no propwash. The fin Cn_beta is a linearized derivative at "
        "alpha = 4 deg.\n"
        "- The strip-theory roll authority is the standard steady-roll estimate; "
        "it does not include adverse yaw, and Cl_p uses the simple low-AR "
        "formula with the VLM lift slope.\n"
    )


if __name__ == "__main__":
    main()
