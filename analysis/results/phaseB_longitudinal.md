# FW-1 Phase B -- longitudinal stability, trim, stall and CG budget

Grid: 3 candidates x 4 LE sweeps x 5 washouts = 60 points. Mass: nominal 0.85 kg, MTOW 1.00 kg. Static-margin target 8.0 % MAC. Runtime 613 s on 10 workers.

## Methods and settings

- **VLM** (wing alone, no elevon): s5010 cambered thin surface, 24 spanwise x 10 chordwise panels per half, wake aligned with the freestream (validated in `analysis/vlm_validation.py`), alpha = [-2.0, 0.0, 2.0, 4.0, 6.0] deg, V = 13.0 m/s, xyz_ref = root LE, c_ref = MAC. `x_np = x_ref - dCm/dCL * MAC`; `Cm` about the NP is the constant term of `Cm - (dCm/dCL) CL`.
- **LiftingLine**: NeuralFoil section model `model_size="large"`, spanwise_resolution 5 per section, sections at y/semispan = [0.0, 0.25, 0.45, 0.65, 0.95, 1.0], wake aligned with the freestream. Elevon = `ControlSurface(symmetric=True, hinge_point=0.75)` on the sections at 0.25/0.45/0.65 semispan, i.e. covering y/s = 0.25..0.95 (params.phaseB.elevon). **Sign**: AeroSandbox deflection is downwards-positive, so negative delta is trailing-edge-up and produces the nose-up moment used for trim.
- **Trim**: bisection on alpha in [-4, 12] deg for Cm = 0 about x_cg (8 bisection steps, ~0.06 deg resolution). `V_trim = sqrt(2 m_nominal g / (rho S CL_trim))`.
- **Stall ratio**: per-section lift coefficient from the LLT solution `cl = 2 Gamma / (V c cos^2 theta)` (reproduces the LLT's internal NeuralFoil section CL to ~0.006 mean). `cl_max_2D(Re)` from the s5010 XFOIL polars at Re = 70k/120k/200k/300k, interpolated linearly in log(Re), clamped to the table ends; Re below 70k is flagged. Re uses the local chord and `V_trim` at m_nominal. `CLmax_trim` is the highest trimmed CL with `max r(y) <= 1`, with delta refined by bisection to 0.5 deg. `V_stall = sqrt(2 m_mtow g / (rho S CLmax_trim))`.
- **Cruise**: delta solved (bisection) so that the trimmed CL equals the CL required at 13.0 m/s and m_nominal. `CD` is the LiftingLine total (inviscid + NeuralFoil profile). An extra `CD0_extra = 0.010` is added for pod, fins and surface roughness (ASSUMPTION) in the `L/D ... extra CD0` column and in the CSV.
- **CG budget**: skin + ribs at the planform area centroid, spar at the span-averaged line `x_LE + 0.30 c`, components at `params.phaseB.layout_x_mm`, nose pod 40 g at its layout station. Allowance placements not in params (ASSUMPTIONS): linkage at the servo station, VTX/antenna at the camera station, adhesive/hardware at the airframe centroid. Battery (172 g, 108 mm long) CG solved so the total CG equals x_cg at SM 8 %, and the SM 6..10 % range is reported.

## Results

| cand | sweep [deg] | washout [deg] | MAC [mm] | x_np [mm] | x_cg(8%) [mm] | dNP LLT-VLM [mm] | CL_trim0 | V_trim0 [m/s] | CLmax_trim | delta@CLmax [deg] | stall y/s | V_stall [m/s] | delta_cruise [deg] | L/D cruise (extra CD0) | x_batt [mm] | x_batt range (SM6..10) [mm] | flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | 18 | 0 | 222.8 | 142.0 | 124.2 | 5.7 | -0.057 | nan | 0.232 | -20.0 | 0.19 | 16.3 | nan | nan | -102.9 | -124.2 .. -81.6 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range);long_nose_needed |
| P1 | 18 | 2 | 222.8 | 141.5 | 123.7 | 5.9 | -0.012 | nan | 0.272 | -20.0 | 0.19 | 15.0 | nan | nan | -105.4 | -126.7 .. -84.1 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range);long_nose_needed |
| P1 | 18 | 3 | 222.8 | 141.4 | 123.6 | 6.3 | 0.001 | 196.7 | 0.283 | -20.0 | 0.19 | 14.7 | nan | nan | -105.8 | -127.1 .. -84.5 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range);long_nose_needed |
| P1 | 18 | 4 | 222.8 | 141.4 | 123.6 | 6.2 | 0.011 | 68.3 | 0.295 | -20.0 | 0.19 | 14.5 | nan | nan | -105.6 | -126.9 .. -84.3 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range);long_nose_needed |
| P1 | 18 | 5 | 222.8 | 141.6 | 123.8 | 5.7 | 0.025 | 46.2 | 0.301 | -18.8 | 0.19 | 14.3 | nan | nan | -104.8 | -126.1 .. -83.5 | cruise_fail(required CL outside the trimmed delta range);long_nose_needed |
| P1 | 22 | 0 | 222.8 | 163.9 | 146.1 | 7.9 | -0.060 | nan | 0.274 | -20.0 | 0.19 | 15.0 | nan | nan | -50.7 | -72.0 .. -29.3 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range) |
| P1 | 22 | 2 | 222.8 | 163.3 | 145.5 | 8.2 | -0.009 | nan | 0.307 | -20.0 | 0.19 | 14.2 | nan | nan | -53.5 | -74.8 .. -32.2 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range) |
| P1 | 22 | 3 | 222.8 | 163.2 | 145.4 | 8.6 | 0.010 | 73.6 | 0.322 | -20.0 | 0.19 | 13.8 | -17.6 | 7.36 | -53.9 | -75.2 .. -32.6 | clmax_grid_limited |
| P1 | 22 | 4 | 222.8 | 163.3 | 145.5 | 8.5 | 0.024 | 46.9 | 0.328 | -18.8 | 0.19 | 13.7 | -16.0 | 7.95 | -53.6 | -74.9 .. -32.3 | - |
| P1 | 22 | 5 | 222.8 | 163.5 | 145.7 | 7.9 | 0.041 | 35.7 | 0.335 | -17.2 | 0.19 | 13.6 | -14.0 | 8.53 | -52.6 | -73.9 .. -31.3 | - |
| P1 | 26 | 0 | 222.8 | 187.3 | 169.5 | 10.5 | -0.061 | nan | 0.301 | -20.0 | 0.19 | 14.3 | nan | nan | 5.6 | -15.7 .. 26.9 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range) |
| P1 | 26 | 2 | 222.8 | 186.6 | 168.8 | 10.8 | -0.005 | nan | 0.325 | -20.0 | 0.19 | 13.8 | -17.6 | 7.50 | 2.5 | -18.8 .. 23.9 | clmax_grid_limited |
| P1 | 26 | 3 | 222.8 | 186.5 | 168.7 | 11.3 | 0.017 | 55.5 | 0.332 | -19.1 | 0.19 | 13.6 | -16.0 | 8.02 | 2.1 | -19.2 .. 23.4 | - |
| P1 | 26 | 4 | 222.8 | 186.6 | 168.8 | 11.1 | 0.030 | 41.8 | 0.340 | -17.8 | 0.19 | 13.5 | -14.2 | 8.63 | 2.6 | -18.7 .. 23.9 | - |
| P1 | 26 | 5 | 222.8 | 186.9 | 169.1 | 10.5 | 0.050 | 32.2 | 0.347 | -16.2 | 0.19 | 13.3 | -12.3 | 9.14 | 3.8 | -17.6 .. 25.1 | - |
| P1 | 30 | 0 | 222.8 | 212.5 | 194.7 | 13.3 | -0.055 | nan | 0.318 | -20.0 | 0.19 | 13.9 | -18.9 | 7.15 | 66.9 | 45.6 .. 88.2 | clmax_grid_limited |
| P1 | 30 | 2 | 222.8 | 211.8 | 194.0 | 13.6 | -0.002 | nan | 0.330 | -19.4 | 0.19 | 13.7 | -16.2 | 7.93 | 63.6 | 42.3 .. 84.9 | - |
| P1 | 30 | 3 | 222.8 | 211.7 | 193.9 | 14.2 | 0.018 | 53.3 | 0.335 | -17.8 | 0.19 | 13.6 | -14.9 | 8.43 | 63.2 | 41.9 .. 84.5 | - |
| P1 | 30 | 4 | 222.8 | 211.9 | 194.0 | 14.0 | 0.035 | 38.8 | 0.341 | -16.6 | 0.19 | 13.4 | -13.2 | 8.91 | 63.8 | 42.5 .. 85.1 | - |
| P1 | 30 | 5 | 222.8 | 212.2 | 194.3 | 13.4 | 0.058 | 30.1 | 0.347 | -15.3 | 0.19 | 13.3 | -11.6 | 9.47 | 65.2 | 43.9 .. 86.5 | - |
| P2 | 18 | 0 | 204.2 | 145.6 | 129.2 | 5.1 | -0.068 | nan | 0.302 | -20.0 | 0.19 | 14.3 | nan | nan | -54.4 | -74.0 .. -34.8 | clmax_grid_limited;cruise_fail(required CL outside the trimmed delta range) |
| P2 | 18 | 2 | 204.2 | 145.1 | 128.8 | 5.2 | -0.013 | nan | 0.336 | -20.0 | 0.19 | 13.5 | -17.1 | 7.43 | -56.6 | -76.3 .. -37.0 | clmax_grid_limited |
| P2 | 18 | 3 | 204.2 | 145.0 | 128.7 | 5.6 | 0.006 | 97.3 | 0.346 | -20.0 | 0.19 | 13.3 | -15.6 | 8.05 | -57.0 | -76.6 .. -37.4 | clmax_grid_limited |
| P2 | 18 | 4 | 204.2 | 145.1 | 128.8 | 5.4 | 0.025 | 45.6 | 0.357 | -18.4 | 0.19 | 13.1 | -13.6 | 8.52 | -56.7 | -76.3 .. -37.0 | - |
| P2 | 18 | 5 | 204.2 | 145.3 | 128.9 | 4.9 | 0.048 | 33.2 | 0.365 | -16.9 | 0.19 | 13.0 | -11.9 | 9.05 | -55.8 | -75.4 .. -36.2 | - |
| P2 | 22 | 0 | 204.2 | 169.4 | 153.1 | 7.3 | -0.069 | nan | 0.352 | -20.0 | 0.19 | 13.2 | -17.5 | 7.57 | 2.2 | -17.4 .. 21.8 | clmax_grid_limited |
| P2 | 22 | 2 | 204.2 | 168.9 | 152.6 | 7.4 | -0.003 | nan | 0.368 | -19.7 | 0.19 | 12.9 | -14.8 | 8.45 | -0.4 | -20.0 .. 19.2 | - |
| P2 | 22 | 3 | 204.2 | 168.8 | 152.5 | 7.9 | 0.019 | 52.1 | 0.373 | -18.1 | 0.19 | 12.9 | -13.2 | 8.89 | -0.7 | -20.3 .. 18.9 | - |
| P2 | 22 | 4 | 204.2 | 168.9 | 152.6 | 7.7 | 0.037 | 37.6 | 0.382 | -16.9 | 0.19 | 12.7 | -11.7 | 9.48 | -0.3 | -19.9 .. 19.3 | - |
| P2 | 22 | 5 | 204.2 | 169.1 | 152.8 | 7.1 | 0.068 | 27.8 | 0.391 | -15.3 | 0.19 | 12.6 | -10.0 | 10.01 | 0.7 | -18.9 .. 20.3 | - |
| P2 | 26 | 0 | 204.2 | 194.9 | 178.6 | 9.7 | -0.064 | nan | 0.370 | -20.0 | 0.19 | 12.9 | -15.6 | 8.20 | 63.2 | 43.6 .. 82.8 | clmax_grid_limited |
| P2 | 26 | 2 | 204.2 | 194.3 | 178.0 | 9.9 | -0.000 | nan | 0.381 | -18.1 | 0.19 | 12.7 | -13.2 | 9.05 | 60.4 | 40.8 .. 80.0 | - |
| P2 | 26 | 3 | 204.2 | 194.3 | 177.9 | 10.5 | 0.026 | 44.8 | 0.385 | -16.9 | 0.19 | 12.6 | -11.7 | 9.46 | 60.1 | 40.5 .. 79.7 | - |
| P2 | 26 | 4 | 204.2 | 194.4 | 178.1 | 10.3 | 0.047 | 33.4 | 0.393 | -15.3 | 0.19 | 12.5 | -10.3 | 9.92 | 60.6 | 41.0 .. 80.2 | - |
| P2 | 26 | 5 | 204.2 | 194.6 | 178.3 | 9.7 | 0.080 | 25.7 | 0.400 | -14.1 | 0.19 | 12.4 | -8.6 | 10.36 | 61.9 | 42.3 .. 81.5 | - |
| P2 | 30 | 0 | 204.2 | 222.5 | 206.1 | 12.3 | -0.063 | nan | 0.369 | -19.4 | 0.19 | 12.9 | -14.6 | 8.47 | 129.7 | 110.1 .. 149.3 | - |
| P2 | 30 | 2 | 204.2 | 221.9 | 205.5 | 12.5 | 0.009 | 77.1 | 0.377 | -16.9 | 0.19 | 12.8 | -12.1 | 9.32 | 126.7 | 107.1 .. 146.4 | - |
| P2 | 30 | 3 | 204.2 | 221.8 | 205.5 | 13.2 | 0.032 | 40.7 | 0.384 | -15.6 | 0.19 | 12.7 | -10.7 | 9.73 | 126.5 | 106.9 .. 146.1 | - |
| P2 | 30 | 4 | 204.2 | 221.9 | 205.6 | 13.0 | 0.055 | 30.9 | 0.390 | -14.4 | 0.19 | 12.6 | -9.3 | 10.20 | 127.1 | 107.5 .. 146.8 | - |
| P2 | 30 | 5 | 204.2 | 222.2 | 205.9 | 12.5 | 0.089 | 24.3 | 0.398 | -12.8 | 0.19 | 12.4 | -7.8 | 10.57 | 128.6 | 109.0 .. 148.2 | - |
| P3 | 18 | 0 | 192.6 | 148.7 | 133.3 | 3.7 | -0.077 | nan | 0.374 | -20.0 | 0.19 | 12.8 | -17.1 | 7.55 | -31.2 | -49.7 .. -12.6 | clmax_grid_limited |
| P3 | 18 | 2 | 192.6 | 148.4 | 133.0 | 3.6 | -0.015 | nan | 0.395 | -19.7 | 0.19 | 12.5 | -14.2 | 8.45 | -32.7 | -51.2 .. -14.1 | - |
| P3 | 18 | 3 | 192.6 | 148.4 | 133.0 | 4.1 | 0.006 | 96.0 | 0.403 | -18.4 | 0.19 | 12.4 | -12.6 | 9.07 | -32.8 | -51.4 .. -14.3 | - |
| P3 | 18 | 4 | 192.6 | 148.4 | 133.0 | 4.1 | 0.027 | 44.2 | 0.411 | -16.9 | 0.19 | 12.2 | -11.0 | 9.63 | -32.5 | -51.1 .. -13.9 | - |
| P3 | 18 | 5 | 192.6 | 148.6 | 133.2 | 3.9 | 0.056 | 30.7 | 0.422 | -15.6 | 0.19 | 12.1 | -9.3 | 10.11 | -31.8 | -50.4 .. -13.3 | - |
| P3 | 22 | 0 | 192.6 | 174.1 | 158.7 | 5.6 | -0.078 | nan | 0.416 | -20.0 | 0.19 | 12.2 | -14.3 | 8.55 | 29.7 | 11.2 .. 48.3 | clmax_grid_limited |
| P3 | 22 | 2 | 192.6 | 173.7 | 158.3 | 5.5 | -0.004 | nan | 0.427 | -17.8 | 0.19 | 12.0 | -11.8 | 9.45 | 28.0 | 9.5 .. 46.6 | - |
| P3 | 22 | 3 | 192.6 | 173.7 | 158.3 | 6.2 | 0.020 | 50.9 | 0.434 | -16.2 | 0.19 | 11.9 | -10.4 | 9.92 | 27.9 | 9.3 .. 46.5 | - |
| P3 | 22 | 4 | 192.6 | 173.8 | 158.4 | 6.2 | 0.050 | 32.5 | 0.444 | -15.0 | 0.19 | 11.8 | -8.9 | 10.33 | 28.3 | 9.8 .. 46.9 | - |
| P3 | 22 | 5 | 192.6 | 174.0 | 158.6 | 5.9 | 0.086 | 24.7 | 0.453 | -13.4 | 0.19 | 11.7 | -7.3 | 10.75 | 29.2 | 10.6 .. 47.7 | - |
| P3 | 26 | 0 | 192.6 | 201.2 | 185.8 | 7.7 | -0.076 | nan | 0.424 | -19.1 | 0.19 | 12.1 | -12.9 | 9.13 | 95.4 | 76.8 .. 113.9 | - |
| P3 | 26 | 2 | 192.6 | 200.8 | 185.4 | 7.7 | 0.006 | 93.3 | 0.435 | -16.2 | 0.19 | 11.9 | -10.3 | 10.02 | 93.6 | 75.0 .. 112.1 | - |
| P3 | 26 | 3 | 192.6 | 200.8 | 185.4 | 8.6 | 0.033 | 39.9 | 0.443 | -15.0 | 0.19 | 11.8 | -8.9 | 10.42 | 93.5 | 74.9 .. 112.0 | - |
| P3 | 26 | 4 | 192.6 | 200.9 | 185.5 | 8.7 | 0.059 | 29.7 | 0.450 | -13.8 | 0.19 | 11.7 | -7.5 | 10.72 | 94.0 | 75.4 .. 112.6 | - |
| P3 | 26 | 5 | 192.6 | 201.1 | 185.7 | 8.4 | 0.102 | 22.7 | 0.459 | -12.2 | 0.19 | 11.6 | -6.1 | 11.18 | 95.0 | 76.5 .. 113.6 | - |
| P3 | 30 | 0 | 192.6 | 230.5 | 215.1 | 9.8 | -0.073 | nan | 0.419 | -17.8 | 0.19 | 12.1 | -12.1 | 9.30 | 166.9 | 148.3 .. 185.4 | - |
| P3 | 30 | 2 | 192.6 | 230.1 | 214.7 | 9.9 | 0.009 | 76.5 | 0.431 | -15.3 | 0.19 | 12.0 | -9.5 | 10.17 | 164.9 | 146.4 .. 183.5 | - |
| P3 | 30 | 3 | 192.6 | 230.1 | 214.7 | 11.1 | 0.033 | 39.5 | 0.438 | -14.1 | 0.24 | 11.9 | -8.2 | 10.56 | 164.9 | 146.3 .. 183.5 | - |
| P3 | 30 | 4 | 192.6 | 230.2 | 214.8 | 11.3 | 0.067 | 28.0 | 0.444 | -12.5 | 0.24 | 11.8 | -6.7 | 10.92 | 165.6 | 147.0 .. 184.1 | - |
| P3 | 30 | 5 | 192.6 | 230.5 | 215.1 | 11.0 | 0.110 | 21.8 | 0.453 | -11.2 | 0.24 | 11.7 | -5.2 | 11.14 | 166.8 | 148.2 .. 185.4 | - |

## Aggregate diagnostics

- Points: 60; trim0 failures: 0; CLmax failures: 0; cruise failures: 9.
- CLmax limitation: stall-limited 0, trim/alpha-bracket-limited 43, grid-limited 17.
- Points with any section Re < 70k in the stall check: 0.
- V_stall at MTOW: min 11.59 m/s, median 12.84 m/s, max 16.29 m/s (requirement 9.5 m/s).
- Cruise L/D incl. extra CD0 = 0.010: min 7.15, median 9.14, max 11.18.

## Limitations

1. **LLT vs VLM neutral point.** The LiftingLine NP sits aft of the VLM NP, and the difference grows with LE sweep (the LLT puts more load outboard on a swept wing, which moves the aerodynamic centre aft). The VLM is the validated solver (mesh-insensitive, matches Helmbold CL_alpha and the quarter-MAC estimate in `analysis/vlm_validation.py`), so x_cg is set from the VLM NP; the LLT NP is reported as a cross-check. If the LLT NP is more realistic the effective static margin is larger than the 8 % target.
2. **LLT mesh sensitivity.** The LiftingLine is not fully converged at 5 panels/section (25 per half): NP, trim CL and elevon authority all shift by a few percent with refinement; the `--sanity` output records a mesh study.
3. **VLM camber-line CL0** is much lower than the 2D viscous airfoil CL0, so the VLM is used only for the neutral point and lift slope, never for trim or stall; trim/stall come from the NeuralFoil-based LiftingLine.
4. **Twist axis.** AeroSandbox twists each section about its leading edge (the twist axis is the quarter-chord line projected on Y-Z). The requested quarter-chord twist would move the tip leading edge by about (c/4) sin(washout) ~ 3 mm, equivalent to ~0.3 deg of dihedral; this is not modelled.
5. **Elevon effect on section cl_max** is ignored (the XFOIL cl_max is the clean-airfoil value); the deflected elevon changes the local cl_max. The stall ratio therefore does not penalise the elevon itself.
6. **Stall ratio Reynolds number.** The section cl comes from the LLT at 13 m/s, while Re for cl_max uses V_trim at m_nominal; the actual stall occurs at V_stall (MTOW), where Re is somewhat higher. The XFOIL cl_max table is clamped outside 70k..300k.
7. **CG budget assumptions.** Skin + ribs are lumped at the area centroid, the spar mass at its span-averaged line, and three allowances have assumed stations (linkage at servos, VTX at the camera, adhesive at the centroid). The budget total is fixed by the component list (no margin); compare `mass_total_budget_g` with the nominal mass.
8. **Trim bracket.** If Cm does not change sign within [-4, 12] deg, that delta has no trim and is reported as infeasible rather than extrapolated.
