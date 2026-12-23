# FW-1 Phase B iteration 2 -- relaxed brackets, hard elevon limit

Grid: candidates ['P2', 'P3'] x sweep [26.0, 28.0, 30.0, 32.0] deg x washout [4.0, 5.0, 6.0, 7.0, 8.0] deg x SM [5.0, 6.0, 8.0] % = 120 points. Mass: nominal 0.85 kg, MTOW 1.00 kg. Runtime 2831 s on 8 workers, LLT 6 panels/section.

## Methods (differences from iteration 1)

- **Trim bracket**: alpha in [-4, 18] deg, 8 bisection steps.
- **Elevon grid**: [-25.0, -20.0, -15.0, -10.0, -5.0, 0.0, 5.0, 10.0] deg, refined by bisection to 0.5 deg. **Hard design limit delta >= -20 deg** (requirements.elevon_deflection_deg.pitch_up = 20) for CLmax_trim; the delta = -25 deg result is reported separately for information only.
- **LLT mesh**: 6 panels per section (36 per half), NeuralFoil model_size="large".
- **Stall ratio Re** uses the ACTUAL trim speed at mass_mtow, `V = sqrt(2 m_mtow g / (rho S CL_trim))`, not the nominal-mass speed. The section cl distribution still comes from the LLT solution (cl is speed-invariant in the incompressible LLT).
- **Tip negative-stall check** at CL = 0.15: min over the span of cl(y)/cl_min_2D(Re), with cl_min_2D the most negative converged cl of the s5010 polar (cl_min = -0.467/-0.362/-0.436/-0.495 at Re = 70k/120k/200k/300k, log-Re interpolation). Both numbers are negative, so the critical section is the largest ratio; flag if > 0.8. Re at the MTOW speed (conservative).
- **CL-target deflections**: secant solve on the trimmed CL at CL = 0.20, 0.31, 0.50 (nominal mass). Pitch authority margin = delta_trim(CL 0.50) - (-20 deg).
- **Battery pod**: battery footprint x_batt +/- 54 mm clipped to [0, c_root]; thickness of the s5010 scaled to c_root; `pod_height_needed = 26 + 2*1.2 - min_thickness` [mm] (given constants). Any footprint part ahead of the root LE is reported as length ahead of LE.
- **Flags**: F1 V_stall(MTOW, delta >= -20) <= 9.5 m/s (relaxed 10.5 reported); F2 |delta_cruise| <= 5 deg; F3 pitch authority margin >= 5 deg; F4 tip negative-stall ratio <= 0.8; F5 stall onset y/semispan <= 0.5.

## Flag counts (of 120)

- F1 V_stall <= 9.5 m/s: 0
- F1 relaxed V_stall <= 10.5 m/s: 0
- F2 |delta_cruise| <= 5 deg: 68
- F3 pitch authority margin >= 5 deg: 17
- F4 tip negative-stall ratio <= 0.8: 120
- F5 stall onset y/s <= 0.5: 120
- **All five flags pass: 0**

## Top 20 (all-flags-pass first, then V_stall ascending, then L/D descending)

| # | cand | sweep | wash | SM [%] | x_cg [mm] | x_np [mm] | CLmax | delta@CLmax | limit reason | V_stall [m/s] | stall y/s | delta_cruise | L/D+CD0 | delta@CL.50 | margin [deg] | neg-stall ratio | x_batt [mm] | pod [mm] | F1 F2 F3 F4 F5 | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | P3 | 26 | 8 | 5 | 192.6 | 202.3 | 0.544 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.64 | 0.24 | 0.5 | 11.79 | -3.5 | 16.5 | 0.10 | 128.3 | 19.0 | n Y Y Y Y | - |
| 2 | P3 | 28 | 8 | 5 | 207.1 | 216.7 | 0.533 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.75 | 0.24 | 0.7 | 11.75 | -3.6 | 16.4 | 0.10 | 163.8 | 25.0 | n Y Y Y Y | - |
| 3 | P3 | 26 | 7 | 5 | 192.2 | 201.8 | 0.533 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.75 | 0.24 | -1.1 | 11.80 | -5.4 | 14.6 | 0.05 | 126.2 | 18.7 | n Y Y Y Y | - |
| 4 | P3 | 26 | 8 | 6 | 190.7 | 202.3 | 0.524 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.84 | 0.24 | -0.3 | 11.76 | -5.3 | 14.7 | 0.10 | 119.0 | 17.3 | n Y Y Y Y | - |
| 5 | P3 | 28 | 7 | 5 | 206.6 | 216.2 | 0.523 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.85 | 0.24 | -0.9 | 11.75 | -5.7 | 14.3 | 0.05 | 161.6 | 24.7 | n Y Y Y Y | - |
| 6 | P3 | 30 | 8 | 5 | 222.1 | 231.8 | 0.521 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.88 | 0.24 | 0.7 | 11.68 | -4.1 | 15.9 | 0.09 | 201.0 | 28.4 | n Y Y Y Y | - |
| 7 | P3 | 28 | 8 | 6 | 205.2 | 216.7 | 0.518 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.91 | 0.24 | -0.2 | 11.70 | -5.6 | 14.4 | 0.10 | 154.5 | 23.6 | n Y Y Y Y | - |
| 8 | P3 | 26 | 6 | 5 | 191.8 | 201.5 | 0.516 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.93 | 0.24 | -2.6 | 11.68 | -7.6 | 12.4 | 0.02 | 124.5 | 18.3 | n Y Y Y Y | - |
| 9 | P3 | 30 | 7 | 5 | 221.6 | 231.3 | 0.512 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.97 | 0.24 | -0.8 | 11.63 | -6.9 | 13.1 | 0.04 | 198.6 | 28.4 | n Y Y Y Y | - |
| 10 | P3 | 26 | 7 | 6 | 190.3 | 201.8 | 0.511 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.98 | 0.24 | -2.0 | 11.70 | -7.8 | 12.2 | 0.06 | 116.9 | 16.9 | n Y Y Y Y | - |
| 11 | P3 | 28 | 6 | 5 | 206.2 | 215.9 | 0.511 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 10.98 | 0.24 | -2.4 | 11.64 | -8.3 | 11.7 | 0.00 | 159.7 | 24.4 | n Y Y Y Y | - |
| 12 | P3 | 30 | 8 | 6 | 220.2 | 231.8 | 0.506 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.03 | 0.24 | 0.0 | 11.71 | -6.6 | 13.4 | 0.09 | 191.7 | 28.3 | n Y Y Y Y | - |
| 13 | P3 | 32 | 8 | 5 | 237.9 | 247.5 | 0.506 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.03 | 0.24 | 0.8 | 11.59 | -5.0 | 15.0 | 0.08 | 239.9 | 28.4 | n Y Y Y Y | - |
| 14 | P3 | 28 | 7 | 6 | 204.7 | 216.2 | 0.506 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.03 | 0.24 | -1.7 | 11.71 | -9.1 | 10.9 | 0.05 | 152.3 | 23.3 | n Y Y Y Y | - |
| 15 | P3 | 26 | 5 | 5 | 191.5 | 201.1 | 0.506 | -15.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.03 | 0.21 | -4.1 | 11.53 | -10.1 | 9.9 | -0.02 | 122.9 | 18.0 | n Y Y Y Y | - |
| 16 | P3 | 30 | 6 | 5 | 221.2 | 230.8 | 0.501 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.09 | 0.24 | -2.2 | 11.55 | -10.0 | 10.0 | -0.00 | 196.5 | 28.4 | n Y Y Y Y | - |
| 17 | P3 | 26 | 4 | 5 | 191.3 | 200.9 | 0.500 | -15.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.10 | 0.21 | -5.5 | 11.28 | -15.0 | 5.0 | -0.05 | 121.8 | 17.8 | n n Y Y Y | - |
| 18 | P3 | 32 | 7 | 5 | 237.4 | 247.0 | 0.499 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.11 | 0.24 | -0.7 | 11.55 | nan | nan | 0.03 | 237.4 | 28.4 | n Y n Y Y | - |
| 19 | P3 | 32 | 8 | 6 | 236.0 | 247.5 | 0.496 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.14 | 0.24 | 0.2 | 11.54 | nan | nan | 0.08 | 230.7 | 28.4 | n Y n Y Y | - |
| 20 | P3 | 30 | 7 | 6 | 219.7 | 231.3 | 0.496 | -10.0 | trim-limited (interior maximum: trimmed CL falls at a more negative delta) | 11.14 | 0.24 | -1.5 | 11.62 | nan | nan | 0.04 | 189.3 | 28.0 | n Y n Y Y | - |

All 120 rows with every field are in `phaseB_longitudinal_it2.csv`.

## Aggregate diagnostics

- Points: 120; CLmax failures: 0; cruise failures: 0; CL(0.50) solve failures: 103.
- CLmax limiting reason: delta-limit 2, trim-limited 118.
- V_stall (MTOW): min 10.64, median 11.65, max 12.80 m/s.
- Cruise L/D incl. extra CD0 0.010: min 9.68, median 11.28, max 11.80.
- Pitch authority margin: min 5.0, median 13.4, max 16.5 deg.
- Tip negative-stall ratio at CL 0.15: min -0.10, median -0.00, max 0.10.
- Pod height needed: min 9.9, median 22.8, max 28.4 mm.
- x_batt: min 60.6, max 239.9 mm (SM-specific).

## Limitations

1. **LLT vs VLM NP.** The LLT NP is aft of the VLM NP and the gap grows with sweep; the VLM is the validated reference and sets x_cg. The LLT NP is reported as a cross-check.
2. **LLT mesh.** 6 panels/section; the NP and trim CL still shift by a few mm / a few hundredths of CL with further refinement.
3. **VLM CL0** (camber line) is much lower than the 2D viscous CL0; the VLM is used only for x_np and CL_alpha.
4. **Twist axis** is the leading edge in AeroSandbox, not the quarter chord (~3 mm tip offset, ~0.3 deg equivalent dihedral).
5. **Elevon cl_max.** The XFOIL cl_max/cl_min are clean-airfoil values; the deflected elevon changes the local cl_max and the hinge-line flow. This is not modelled.
6. **Stall Re.** Re uses the MTOW trim speed but the cl distribution is from the 13 m/s LLT solution (cl is speed-invariant in the LLT; the NeuralFoil Re effect on the distribution is neglected). XFOIL cl_max and cl_min are clamped outside Re 70k..300k.
7. **cl_min definition.** The XFOIL polars only span alpha about -6..+16 deg, so cl_min is the most negative converged point of the polar (-0.36..-0.50), not a true negative-stall limit; the negative-stall ratio is therefore indicative.
8. **CG budget assumptions** are unchanged from iteration 1 (skin+ribs at the area centroid, spar at the span-averaged 0.30c line, assumed allowance stations). The pod height uses the given 26 mm inner height + 2 x 1.2 mm shell, compared with the full airfoil thickness at the battery station; a negative value means the airfoil is already thicker than the pod needs.
9. **Trim bracket** is [-4, 18] deg; if Cm does not change sign the delta is reported infeasible rather than extrapolated.
