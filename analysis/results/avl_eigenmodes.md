# FW-1 AVL eigenmodes (trimmed level flight)

AVL linearised equations of motion about the trimmed level-flight condition: MASS file loaded, MSET applied, OPER C1 trim (alpha -> CL, elevator -> Cm=0), MODE N eigenvalues. The reference point Xref is taken from the mass-file CG (SYSMAT), not cad.x_cg_target_mm. Of the 12 states (u,v,x,w,p,y,q,r,z,the,phi,psi) the four pure integrators x,y,z,psi give zero eigenvalues that EIGSOL drops; 8 eigenvalues remain, i.e. 5 physical modes. Complex pairs are reported once (positive imaginary part); the conjugate partner has the same sigma and -omega. Aerodynamics are quasi-steady (no unsteady/added-mass terms).

AVL's C1 trim leaves the run-case elevation THE = 0, which makes the body x-axis horizontal (flight path gamma = -alpha, a descending path). For level flight the pitch attitude must equal alpha, so the primary results here set THE = trimmed alpha in the MODE 'M' submenu ('E <value>') before N; that yields the r*tan(THE) term in phi_dot and the g*sin(THE) gravity coupling in w_dot. The THE=0 values are kept as *_the0 for comparison. Both variants use the same trim (EXEC does not depend on THE; verified to 1e-4 deg).

Primary results use `THE = trimmed alpha (physically correct level flight)`; `THE = 0 (AVL C1 default; body x-axis horizontal)` is retained only for comparison.

analysis/avl/fw1*.mass: Lunit=1 m, Munit=1 kg, Tunit=1 s, g=9.81, rho=1.225; data line order mass x y z Ixx Iyy Izz Ixy Ixz Iyz where Ixy=integral(xy dm), Ixz=integral(xz dm), Iyz=integral(yz dm) are RAW integrals (tensor off-diagonals are -Ixy, -Ixz, -Iyz). AVL computes the CG and inertias about that CG from the single item placed at the CG.

Reference: Sref = 0.25998 m2, Cref = 0.1926 m, Bref = 1.400 m. MIL-F-8785C Level 1 class I limits are quoted as a loose sanity reference only (FW-1 is a small UAV flying wing, not a manned aircraft); 'pass' means inside the quoted band, not airworthiness.

## Mode summary (THE = trimmed alpha, physically correct)

| case | CG [mm] | V [m/s] | CL | SP wn [rad/s] | SP zeta | phugoid wn | phugoid zeta | DR wn | DR zeta | DR zeta*wn | roll tau [s] | spiral |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| xbatt139_V13 | 184.9 | 13 | 0.3288 | 13.47 | 0.580 | 0.922 | 0.0174 | 5.28 | 0.101 | 0.535 | 0.0648 | sigma=+0.0524, t2=13.2 s |
| xbatt159_V13 | 188.7 | 13 | 0.3288 | 12.35 | 0.625 | 0.887 | 0.0153 | 5.25 | 0.101 | 0.530 | 0.0648 | sigma=+0.0535, t2=13.0 s |
| xbatt179_V13 | 192.5 | 13 | 0.3288 | 11.01 | 0.691 | 0.830 | 0.0143 | 5.21 | 0.101 | 0.524 | 0.0648 | sigma=+0.0545, t2=12.7 s |
| xbatt159_V11 | 188.7 | 11 | 0.4593 | 10.52 | 0.621 | 1.050 | 0.0038 | 4.89 | 0.092 | 0.451 | 0.0765 | sigma=+0.0895, t2=7.7 s |
| xbatt159_V17 | 188.7 | 17 | 0.1923 | 16.05 | 0.629 | 0.676 | 0.0397 | 6.38 | 0.111 | 0.705 | 0.0496 | sigma=+0.0178, t2=38.9 s |

## Effect of elevation THE (THE = 0 vs THE = trimmed alpha)

Lateral modes:

| case | spiral, THE=0 | spiral, THE=alpha | DR zeta, THE=0 | DR zeta, THE=alpha | roll tau [s], THE=0 | roll tau [s], THE=alpha |
|---|---|---|---|---|---|---|
| xbatt139_V13 | sigma=-0.0179, t1/2=38.8 s | sigma=+0.0524, t2=13.2 s | 0.0950 | 0.1013 | 0.0648 | 0.0648 |
| xbatt159_V13 | sigma=-0.0139, t1/2=49.9 s | sigma=+0.0535, t2=13.0 s | 0.0948 | 0.1009 | 0.0648 | 0.0648 |
| xbatt179_V13 | sigma=-0.0100, t1/2=69.6 s | sigma=+0.0545, t2=12.7 s | 0.0947 | 0.1006 | 0.0648 | 0.0648 |
| xbatt159_V11 | sigma=-0.0135, t1/2=51.3 s | sigma=+0.0895, t2=7.7 s | 0.0824 | 0.0923 | 0.0765 | 0.0765 |
| xbatt159_V17 | sigma=-0.0164, t1/2=42.4 s | sigma=+0.0178, t2=38.9 s | 0.1079 | 0.1105 | 0.0496 | 0.0496 |

Longitudinal modes:

| case | SP wn, THE=0 | SP zeta, THE=0 | SP wn, THE=alpha | SP zeta, THE=alpha | phugoid zeta, THE=0 | phugoid zeta, THE=alpha | phugoid period [s], THE=alpha |
|---|---|---|---|---|---|---|
| xbatt139_V13 | 13.44 | 0.579 | 13.47 | 0.580 | 0.0499 | 0.0174 | 6.818 |
| xbatt159_V13 | 12.32 | 0.625 | 12.35 | 0.625 | 0.0454 | 0.0153 | 7.087 |
| xbatt179_V13 | 10.98 | 0.691 | 11.01 | 0.691 | 0.0411 | 0.0143 | 7.575 |
| xbatt159_V11 | 10.46 | 0.620 | 10.52 | 0.621 | 0.0446 | 0.0038 | 5.982 |
| xbatt159_V17 | 16.04 | 0.629 | 16.05 | 0.629 | 0.0586 | 0.0397 | 9.299 |

## Modes per case

### xbatt139_V13 (battery x = 139 mm, V = 13 m/s)

Trim: alpha = 5.813 deg, elevator = 2.483 deg, CL = 0.32881, CD = 0.01590, CG = 184.87 mm, mass = 0.9020 kg; THE = 5.813 deg.

| mode | lambda THE=0 [1/s] | lambda THE=alpha [1/s] | omega_n [rad/s] | zeta | period [s] | time to half/double [s] | dominant states |
|---|---|---|---|---|---|---|---|
| roll_subsidence (pass) | -15.4259 | -15.4273 | 15.4273 | 1.0000 | - | 0.04 (half) | p, r, v |
| dutch_roll (pass) | -0.5009 +/- 5.2506j | -0.5353 +/- 5.2562j | 5.2834 | 0.1013 | 1.195 | 1.29 (half) | v, r, p |
| short_period (pass) | -7.7818 +/- 10.9575j | -7.8119 +/- 10.9789j | 13.4745 | 0.5798 | 0.572 | 0.09 (half) | w, q, u |
| spiral (pass) | -0.0179 | +0.0524 | 0.0524 | -1.0000 | - | 13.23 (double) | psi, phi, r |
| phugoid (FAIL) | -0.0461 +/- 0.9228j | -0.0160 +/- 0.9215j | 0.9217 | 0.0174 | 6.818 | 43.32 (half) | u, the, q |

### xbatt159_V13 (battery x = 159 mm, V = 13 m/s)

Trim: alpha = 5.589 deg, elevator = 3.114 deg, CL = 0.32881, CD = 0.01580, CG = 188.69 mm, mass = 0.9020 kg; THE = 5.589 deg.

| mode | lambda THE=0 [1/s] | lambda THE=alpha [1/s] | omega_n [rad/s] | zeta | period [s] | time to half/double [s] | dominant states |
|---|---|---|---|---|---|---|---|
| roll_subsidence (pass) | -15.4304 | -15.4317 | 15.4317 | 1.0000 | - | 0.04 (half) | p, r, v |
| dutch_roll (pass) | -0.4968 +/- 5.2173j | -0.5298 +/- 5.2226j | 5.2495 | 0.1009 | 1.203 | 1.31 (half) | v, r, p |
| short_period (pass) | -7.6960 +/- 9.6193j | -7.7227 +/- 9.6408j | 12.3525 | 0.6252 | 0.652 | 0.09 (half) | w, q, u |
| spiral (pass) | -0.0139 | +0.0535 | 0.0535 | -1.0000 | - | 12.96 (double) | psi, phi, r |
| phugoid (FAIL) | -0.0403 +/- 0.8882j | -0.0136 +/- 0.8866j | 0.8867 | 0.0153 | 7.087 | 50.94 (half) | u, the, q |

### xbatt179_V13 (battery x = 179 mm, V = 13 m/s)

Trim: alpha = 5.366 deg, elevator = 3.744 deg, CL = 0.32881, CD = 0.01573, CG = 192.50 mm, mass = 0.9020 kg; THE = 5.366 deg.

| mode | lambda THE=0 [1/s] | lambda THE=alpha [1/s] | omega_n [rad/s] | zeta | period [s] | time to half/double [s] | dominant states |
|---|---|---|---|---|---|---|---|
| roll_subsidence (pass) | -15.4354 | -15.4366 | 15.4366 | 1.0000 | - | 0.04 (half) | p, r, v |
| dutch_roll (pass) | -0.4927 +/- 5.1798j | -0.5243 +/- 5.1849j | 5.2113 | 0.1006 | 1.212 | 1.32 (half) | v, r, p |
| short_period (pass) | -7.5933 +/- 7.9363j | -7.6157 +/- 7.9579j | 11.0148 | 0.6914 | 0.790 | 0.09 (half) | w, q, u |
| spiral (pass) | -0.0100 | +0.0545 | 0.0545 | -1.0000 | - | 12.72 (double) | psi, phi, r |
| phugoid (FAIL) | -0.0342 +/- 0.8312j | -0.0118 +/- 0.8294j | 0.8295 | 0.0143 | 7.575 | 58.63 (half) | u, the, q |

### xbatt159_V11 (battery x = 159 mm, V = 11 m/s)

Trim: alpha = 7.568 deg, elevator = 2.302 deg, CL = 0.45925, CD = 0.02100, CG = 188.69 mm, mass = 0.9020 kg; THE = 7.568 deg.

| mode | lambda THE=0 [1/s] | lambda THE=alpha [1/s] | omega_n [rad/s] | zeta | period [s] | time to half/double [s] | dominant states |
|---|---|---|---|---|---|---|---|
| roll_subsidence (pass) | -13.0648 | -13.0687 | 13.0687 | 1.0000 | - | 0.05 (half) | p, r, v |
| dutch_roll (pass) | -0.4019 +/- 4.8595j | -0.4515 +/- 4.8695j | 4.8904 | 0.0923 | 1.290 | 1.54 (half) | v, r, p |
| short_period (pass) | -6.4872 +/- 8.2080j | -6.5303 +/- 8.2424j | 10.5158 | 0.6210 | 0.762 | 0.11 (half) | w, q, u |
| spiral (FAIL) | -0.0135 | +0.0895 | 0.0895 | -1.0000 | - | 7.74 (double) | psi, phi, r |
| phugoid (FAIL) | -0.0471 +/- 1.0534j | -0.0040 +/- 1.0504j | 1.0504 | 0.0038 | 5.982 | 174.33 (half) | u, q, the |

### xbatt159_V17 (battery x = 159 mm, V = 17 m/s)

Trim: alpha = 3.535 deg, elevator = 3.942 deg, CL = 0.19228, CD = 0.01237, CG = 188.69 mm, mass = 0.9020 kg; THE = 3.535 deg.

| mode | lambda THE=0 [1/s] | lambda THE=alpha [1/s] | omega_n [rad/s] | zeta | period [s] | time to half/double [s] | dominant states |
|---|---|---|---|---|---|---|---|
| roll_subsidence (pass) | -20.1410 | -20.1413 | 20.1413 | 1.0000 | - | 0.03 (half) | p, r, phi |
| dutch_roll (pass) | -0.6883 +/- 6.3392j | -0.7052 +/- 6.3415j | 6.3806 | 0.1105 | 0.991 | 0.98 (half) | v, r, p |
| short_period (pass) | -10.0885 +/- 12.4673j | -10.1013 +/- 12.4777j | 16.0539 | 0.6292 | 0.504 | 0.07 (half) | w, q, the |
| spiral (pass) | -0.0164 | +0.0178 | 0.0178 | -1.0000 | - | 38.93 (double) | psi, phi, r |
| phugoid (FAIL) | -0.0397 +/- 0.6765j | -0.0268 +/- 0.6757j | 0.6762 | 0.0397 | 9.299 | 25.82 (half) | u, the, q |

## MIL-F-8785C Level-1 class-I reference check

| case | mode | value (THE=alpha) | value (THE=0) | reference | verdict (THE=alpha) | verdict (THE=0) |
|---|---|---|---|---|---|---|
| xbatt139_V13 | roll_subsidence | 0.065 | 0.065 | MIL-F-8785C L1 class I: tau = 1/|sigma| < 1 s | pass | pass |
| xbatt139_V13 | dutch_roll | zeta=0.101, zeta_omega_n=0.535 | zeta=0.095, zeta_omega_n=0.501 | MIL-F-8785C L1 class I: zeta >= 0.08, zeta*wn >= 0.15 rad/s | pass | pass |
| xbatt139_V13 | short_period | 0.580 | 0.579 | MIL-F-8785C L1 class I: 0.35 <= zeta <= 1.3 | pass | pass |
| xbatt139_V13 | spiral | 13.226 | stable | MIL-F-8785C L1 class I: stable, or time to double > 12 s | pass | pass |
| xbatt139_V13 | phugoid | 0.017 | 0.050 | MIL-F-8785C L1 class I: zeta > 0.04 | FAIL | pass |
| xbatt159_V13 | roll_subsidence | 0.065 | 0.065 | MIL-F-8785C L1 class I: tau = 1/|sigma| < 1 s | pass | pass |
| xbatt159_V13 | dutch_roll | zeta=0.101, zeta_omega_n=0.530 | zeta=0.095, zeta_omega_n=0.497 | MIL-F-8785C L1 class I: zeta >= 0.08, zeta*wn >= 0.15 rad/s | pass | pass |
| xbatt159_V13 | short_period | 0.625 | 0.625 | MIL-F-8785C L1 class I: 0.35 <= zeta <= 1.3 | pass | pass |
| xbatt159_V13 | spiral | 12.957 | stable | MIL-F-8785C L1 class I: stable, or time to double > 12 s | pass | pass |
| xbatt159_V13 | phugoid | 0.015 | 0.045 | MIL-F-8785C L1 class I: zeta > 0.04 | FAIL | pass |
| xbatt179_V13 | roll_subsidence | 0.065 | 0.065 | MIL-F-8785C L1 class I: tau = 1/|sigma| < 1 s | pass | pass |
| xbatt179_V13 | dutch_roll | zeta=0.101, zeta_omega_n=0.524 | zeta=0.095, zeta_omega_n=0.493 | MIL-F-8785C L1 class I: zeta >= 0.08, zeta*wn >= 0.15 rad/s | pass | pass |
| xbatt179_V13 | short_period | 0.691 | 0.691 | MIL-F-8785C L1 class I: 0.35 <= zeta <= 1.3 | pass | pass |
| xbatt179_V13 | spiral | 12.718 | stable | MIL-F-8785C L1 class I: stable, or time to double > 12 s | pass | pass |
| xbatt179_V13 | phugoid | 0.014 | 0.041 | MIL-F-8785C L1 class I: zeta > 0.04 | FAIL | pass |
| xbatt159_V11 | roll_subsidence | 0.077 | 0.077 | MIL-F-8785C L1 class I: tau = 1/|sigma| < 1 s | pass | pass |
| xbatt159_V11 | dutch_roll | zeta=0.092, zeta_omega_n=0.451 | zeta=0.082, zeta_omega_n=0.402 | MIL-F-8785C L1 class I: zeta >= 0.08, zeta*wn >= 0.15 rad/s | pass | pass |
| xbatt159_V11 | short_period | 0.621 | 0.620 | MIL-F-8785C L1 class I: 0.35 <= zeta <= 1.3 | pass | pass |
| xbatt159_V11 | spiral | 7.744 | stable | MIL-F-8785C L1 class I: stable, or time to double > 12 s | FAIL | pass |
| xbatt159_V11 | phugoid | 0.004 | 0.045 | MIL-F-8785C L1 class I: zeta > 0.04 | FAIL | pass |
| xbatt159_V17 | roll_subsidence | 0.050 | 0.050 | MIL-F-8785C L1 class I: tau = 1/|sigma| < 1 s | pass | pass |
| xbatt159_V17 | dutch_roll | zeta=0.111, zeta_omega_n=0.705 | zeta=0.108, zeta_omega_n=0.688 | MIL-F-8785C L1 class I: zeta >= 0.08, zeta*wn >= 0.15 rad/s | pass | pass |
| xbatt159_V17 | short_period | 0.629 | 0.629 | MIL-F-8785C L1 class I: 0.35 <= zeta <= 1.3 | pass | pass |
| xbatt159_V17 | spiral | 38.930 | stable | MIL-F-8785C L1 class I: stable, or time to double > 12 s | pass | pass |
| xbatt159_V17 | phugoid | 0.040 | 0.059 | MIL-F-8785C L1 class I: zeta > 0.04 | FAIL | pass |

## Weak modes

- **dutch roll** at xbatt139_V13 (184.9 mm CG, V = 13 m/s): zeta = 0.101, zeta*wn = 0.535 rad/s. Low yaw/roll damping from the small tip-fin volume of a tailless wing.
- **spiral** at xbatt139_V13 (184.9 mm CG, V = 13 m/s): unstable, t2 = 13.2 s. Dihedral effect and weathercock stability nearly cancel; with the correct theta=alpha the r*tan(theta) yaw-into-roll coupling tips it slightly divergent.
- **phugoid** at xbatt139_V13 (184.9 mm CG, V = 13 m/s): zeta = 0.0174. Altitude/speed exchange at nearly constant AoA, damped almost only by drag, so a high-L/D airframe has very little margin.
- **dutch roll** at xbatt159_V13 (188.7 mm CG, V = 13 m/s): zeta = 0.101, zeta*wn = 0.530 rad/s. Low yaw/roll damping from the small tip-fin volume of a tailless wing.
- **spiral** at xbatt159_V13 (188.7 mm CG, V = 13 m/s): unstable, t2 = 13.0 s. Dihedral effect and weathercock stability nearly cancel; with the correct theta=alpha the r*tan(theta) yaw-into-roll coupling tips it slightly divergent.
- **phugoid** at xbatt159_V13 (188.7 mm CG, V = 13 m/s): zeta = 0.0153. Altitude/speed exchange at nearly constant AoA, damped almost only by drag, so a high-L/D airframe has very little margin.
- **dutch roll** at xbatt179_V13 (192.5 mm CG, V = 13 m/s): zeta = 0.101, zeta*wn = 0.524 rad/s. Low yaw/roll damping from the small tip-fin volume of a tailless wing.
- **spiral** at xbatt179_V13 (192.5 mm CG, V = 13 m/s): unstable, t2 = 12.7 s. Dihedral effect and weathercock stability nearly cancel; with the correct theta=alpha the r*tan(theta) yaw-into-roll coupling tips it slightly divergent.
- **phugoid** at xbatt179_V13 (192.5 mm CG, V = 13 m/s): zeta = 0.0143. Altitude/speed exchange at nearly constant AoA, damped almost only by drag, so a high-L/D airframe has very little margin.
- **dutch roll** at xbatt159_V11 (188.7 mm CG, V = 11 m/s): zeta = 0.092, zeta*wn = 0.451 rad/s. Low yaw/roll damping from the small tip-fin volume of a tailless wing.
- **spiral** at xbatt159_V11 (188.7 mm CG, V = 11 m/s): unstable, t2 = 7.7 s. Dihedral effect and weathercock stability nearly cancel; with the correct theta=alpha the r*tan(theta) yaw-into-roll coupling tips it slightly divergent.
- **phugoid** at xbatt159_V11 (188.7 mm CG, V = 11 m/s): zeta = 0.0038. Altitude/speed exchange at nearly constant AoA, damped almost only by drag, so a high-L/D airframe has very little margin.
- **dutch roll** at xbatt159_V17 (188.7 mm CG, V = 17 m/s): zeta = 0.111, zeta*wn = 0.705 rad/s. Low yaw/roll damping from the small tip-fin volume of a tailless wing.
- **spiral** at xbatt159_V17 (188.7 mm CG, V = 17 m/s): unstable, t2 = 38.9 s. Dihedral effect and weathercock stability nearly cancel; with the correct theta=alpha the r*tan(theta) yaw-into-roll coupling tips it slightly divergent.
- **phugoid** at xbatt159_V17 (188.7 mm CG, V = 17 m/s): zeta = 0.0397. Altitude/speed exchange at nearly constant AoA, damped almost only by drag, so a high-L/D airframe has very little margin.

## Notes

- Modes are identified from eigenvector character, not from EISPACK ordering; dominant states are the three largest among the dynamic states u, w, q, theta, v, p, r, phi, psi. Position states x, y, z are pure integrators and are excluded.
- The eigenvalues are computed about the mass-file CG (Xref from SYSMAT), which differs from the derivative-task reference cad.x_cg_target_mm = 190.7 mm.
- For real eigenvalues omega = 0, so omega_n = |sigma| and |zeta| = 1 by definition (zeta = -1 for a divergent real root); judge those modes by tau (roll) or by stability / time to double (spiral), not by zeta.
- AVL uses quasi-steady aerodynamics in the system matrix (the rate derivatives are steady-state VLM values); unsteady (Wagner) lag and added-mass terms are not included, so short-period damping is not penalised by unsteady lag as it would be in a full model.
- Elevation THE: AVL's C1 trim leaves THE = 0, i.e. a body x-axis parallel to the horizon and a flight path descending at gamma = -alpha. Level flight requires the pitch attitude to equal alpha, so THE = alpha is the physically correct baseline; it adds the r*tan(THE) term to phi_dot and the g*sin(THE)*d(theta) gravity term to w_dot. At the nominal case this moves the spiral from sigma = -0.0139 /s (THE=0) to +0.0535 /s (THE=alpha, t2 = 13.0 s) and drops the phugoid zeta from 0.0454 to 0.0153; the short-period, Dutch-roll and roll roots move only slightly. The THE=alpha values are the ones to trust.
- Same-CG cases differing in V: the short-period frequency and the roll-subsidence rate rise roughly with V, the phugoid frequency falls roughly as 1/V, the Dutch-roll damping improves with V, and the divergent spiral slows as V rises (t2 = 7.7 s at 11 m/s, 13.0 s at 13 m/s, 38.9 s at 17 m/s).