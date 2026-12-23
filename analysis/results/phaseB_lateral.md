# FW-1 Phase B -- lateral-directional analysis

AeroSandbox 4.2.10 VLM, V = 13.0 m/s, alpha = 4.0 deg, central difference over beta = -2/+2 deg. Planform: b = 1400 mm, c_root = 247.6 mm, c_tip = 123.8 mm, LE sweep = 26 deg, washout = 8 deg. xyz_ref = (190.7, 0, 0) mm. Runtime 177 s.

## Sign convention

- AeroSandbox body axes: x forward, y starboard, z down; Cn > 0 = nose-right, CY > 0 = side force to starboard, Cl > 0 = roll-right.
- beta > 0 corresponds to relative wind from starboard (freestream has a -y geometry component).
- Therefore positive Cn_beta is weathercock-stable and negative Cl_beta is dihedral-stable.
- Checks: wing-alone Cn_beta = +0.000019/deg, with fins +0.000421/deg (fins add weathercock stability); a +10 deg dihedral wing gives Cl_beta = -0.002400/deg (stable sign).

## Lateral derivatives vs fin height scale

Fin chords fixed (110/60 mm), LE sweep 30 deg, root LE at the wing-tip LE (x = 341.4 mm), root z = 0, y = +-(semispan + 2.0 mm).

| fin scale | height [mm] | fin area (2) [m2] | Cn_beta [/deg] | Cl_beta [/deg] | CY_beta [/deg] | Cn_beta [/rad] |
|---|---|---|---|---|---|---|
| wing alone (no fins) | -- | 0 | +0.000019 | +0.000129 | +0.000005 | +0.001085 |
| x0.80 | 96.0 | 0.0163 | +0.000276 | -0.000381 | -0.001957 | +0.015822 |
| x1.00 | 120.0 | 0.0204 | +0.000421 | -0.000541 | -0.002891 | +0.024096 |
| x1.25 | 150.0 | 0.0255 | +0.000633 | -0.000732 | -0.004170 | +0.036247 |
| x1.50 | 180.0 | 0.0306 | +0.000877 | -0.000930 | -0.005544 | +0.050257 |

Targets: Cn_beta >= +0.0007 /deg (weathercock stable), Cl_beta < 0.0 /deg (dihedral stable).

**Recommendation:** smallest fin scale meeting the Cn_beta target = **x1.50** (Cn_beta +0.000877 /deg).

## Roll authority (strip theory)

Elevons 0.25-0.95 of semispan, chord fraction 0.25. theta_f = 2.0944 rad, tau = 0.6090. cl_alpha(2D) = 5.6549 /rad; CL_alpha(VLM) = 4.5486 /rad. integral(c*y dy) = 0.033935 m3. Cl_delta_a = 0.6422 /rad (0.011208 /deg), differential both sides. Cl_p = -0.6318 /rad.

| delta_a [deg] | Cl_roll | pb/2V |
|---|---|---|
| 10 | 0.1121 | 0.1774 |
| 15 | 0.1681 | 0.2661 |

Target pb/2V >= 0.070 at 15 deg: **PASS**.

## Numerical treatment and caveats

- **Wake.** Lateral derivatives use the AeroSandbox default rigid wake (align_trailing_vortices_with_wind=False). The aligned wake validated for the longitudinal alpha sweep is unusable in sideslip: the wing-alone Cl_beta grows with mesh refinement, and the tip-fin case is singular (full-airplane CL at beta = 0 went to 15.5 at ns=24). All numbers in that audit block are for diagnosis only.
- **Fin placement.** A 2 mm outboard gap is used. At exactly y = semispan the VLM wing-tip wake (shed at the 3/4-chord bound vortex) lies on the fin root chord, and the coupled solution is mesh-erratic: at gap 0, Cn_beta = +0.000474 (12/6), +0.000490 (24/10), +0.000865 (36/12). The 2 mm-gap results are stable to a few percent over 12-36 spanwise panels; gap and mesh sensitivity are in the JSON.
- **VLM limits.** Potential flow: no viscous fin stall, no tip-vortex core model, no propwash. The fin Cn_beta is a linearized derivative at alpha = 4 deg.
- The strip-theory roll authority is the standard steady-roll estimate; it does not include adverse yaw, and Cl_p uses the simple low-AR formula with the VLM lift slope.
