# FW-1 JSBSim validation

FDM: `sim/FW1/FW1.xml`. Propulsion is modelled as JSBSim
`<external_reactions>` (thrust force + motor-torque moment + an rpm probe)
instead of a JSBSim engine, so the same file loads in pip jsbsim and in the
JSBSim embedded in FlightGear 2024.1.7. Script: `sim/validate_jsbsim.py`
(JSBSim 1.3.3 Oct 16 2026 00:34:01, dt = 1/120 s, ISA atmosphere).
All numbers below are produced by that script; the logs and plots are in this
folder.

## 1. Trim at 13 m/s, level flight

| quantity | AVL (raw, about Xref) | AVL re-solved (CG, JSBSim CL) | JSBSim | JSBSim - AVL(CG) |
|---|---|---|---|---|
| airspeed | 13.00 m/s | 13.00 m/s | 13.00 m/s | - |
| mass | 0.902 kg | 0.902 kg | 0.902 kg | - |
| CL | 0.3288 | 0.3383 | 0.3383 | - |
| alpha | 5.463 deg | 5.761 deg | 5.708 deg | -0.053 deg |
| elevator (TE down) | 3.469 deg | 3.026 deg | 3.005 deg | -0.021 deg |
| throttle | - | - | 0.591 | - |
| thrust | - | - | 0.667 N | - |
| propeller | - | - | 5819 rpm | - |

AVL's Cm is about Xref = 0.1907 m; the CG is at
0.188686 m, 2.01 mm forward.
Referenced to the CG the lift at Xref adds a nose-down term
dCm = -0.00354 at the trim CL, so AVL was re-solved with that term
and at the JSBSim CL. The JSBSim trim is at 300 m (rho = 1.190 kg/m3) while AVL
used sea-level density, hence CL = 0.338 instead of
0.329. JSBSim also places AERORP at 0.1907 m and transfers the
force to the CG, so the second column is the apples-to-apples comparison.

Against the raw AVL trim the JSBSim values are alpha
+0.24 deg and elevator
-0.46 deg; most of that is the CG/AERORP arm
and the density difference, not a model difference. After both corrections the
residual is -0.053 deg / -0.021 deg, from the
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

- altitude 300.00 m -> 300.00 m (range 300.00 .. 300.00 m)
- airspeed 13.00 -> 13.00 m/s
- alpha 5.71 deg (mean), |phi| max 5.71 deg
- aileron trim computed for the motor torque: +0.163 deg
  (fcs/aileron-cmd-norm), giving L = 0 at the trim point

![trim hold](trim_level.png)

## 3. Dynamic modes

Eigenvalues of the numerical linearization at the 13 m/s trim (throttle and
controls fixed), compared with the AVL MODE output:

| mode | AVL (CG 188.69 mm) | JSBSim, motor on | JSBSim, motor off |
|---|---|---|---|
| short period | wn 12.319 rad/s, zeta 0.625 | wn 13.982 rad/s, zeta 0.605 | wn 13.982 rad/s, zeta 0.605 |
| phugoid | wn 0.889 rad/s, zeta 0.045 | wn 0.901 rad/s, zeta 0.169 | wn 0.896 rad/s, zeta 0.101 |
| Dutch roll | wn 5.241 rad/s, zeta 0.095 | wn 5.209 rad/s, zeta 0.106 | wn 5.209 rad/s, zeta 0.106 |
| roll subsidence | sigma -15.430 1/s, tau 0.0648 s | sigma -16.267 1/s, tau 0.0615 s | sigma -16.267 1/s, tau 0.0615 s |
| spiral | sigma -0.0139 1/s, t_half 49.9 s (stable) | sigma +0.0538 1/s, t_double 12.9 s (unstable) | sigma +0.0538 1/s, t_double 12.9 s (unstable) |

The AVL numbers are the MODE output at xbatt159_V13 (nominal CG 188.69 mm,
13 m/s, sea level).  The JSBSim columns are the eigenvalues of the 8-state
system matrix built by `linearize()` at the JSBSim trim (300 m, rho = 1.19),
with the motor running (aileron trim active) and with the motor off
(throttle 0, aileron 0, propeller windmilling).  The lateral modes are
insensitive to the motor state; only the phugoid damping changes.

Short period, Dutch-roll frequency and roll subsidence agree with AVL to
+13.5 %, -0.6 % and +5.4 %.  The Dutch-roll damping is
+12 % AVL's
(zeta 0.106 vs 0.095), partly
because JSBSim's body-axis side force includes the drag projection (about 10 %
of CY_beta) that the stability-axis AVL derivative does not.  The phugoid
frequency agrees within
1.3 %, but its
damping is much higher than AVL's
(zeta 0.169 vs 0.045): the
model carries the +0.010 CD margin at trim (CD 0.0258 vs AVL 0.0158) and the
small pitch inertia makes the damping sensitive to the drag and thrust terms.

The spiral does not reproduce AVL's stable sign, and it is now clear that the
stable AVL root is an artefact of AVL's own linearization.  FW1.xml evaluates
the lateral moment derivatives exactly as AVL defines them: stability-axis
rates p_s = p cos(a) + r sin(a), r_s = -p sin(a) + r cos(a); Cl_s and Cn_s
from the AVL ST derivatives; then Cl_b = cos(a) Cl_s - sin(a) Cn_s and
Cn_b = sin(a) Cl_s + cos(a) Cn_s for the JSBSim body axes.  At the trim alpha
this is algebraically identical to the body-rotated coefficients used before,
so the linearization does not change: sigma_spiral = +0.0538 1/s.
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
AVL's value: -0.01428 1/s (t_half 48.5 s, AVL 49.9 s).  The
nonlinear JSBSim model confirms the unstable spiral: from a 1 deg bank the
bank grows to about 40 deg in 36 s.  Matching AVL's stable sign would require
removing the tan(alpha) r term from the attitude kinematics, which is wrong in
body axes and cannot be done in JSBSim's exact 6-DOF propagation.


Pitch doublet (elevator +/-1.0 deg, 0.2 s each half, from the trim):

- short-period damped frequency f = 2.08 Hz
- damping ratio zeta = 0.45 (fit of q(t) over 0.4-1.6 s)
- time constant tau = 1/(zeta*wn) = 0.150 s
  (the oscillation is heavily damped, so the damping depends on the fit
  window: windows between 0.4 and 2.0 s after the doublet give
  f = 2.0 +/- 0.1 Hz and zeta = 0.45 +/- 0.05; the 0.4-1.6 s window holds the
  largest free-response amplitudes)

Roll doublet (aileron +/-2.0 deg, 0.3 s each half, from the trim):

- steady roll rate p_ss = 0.528 rad/s
- roll time constant from the 63 % rise time: 0.10 s
- analytic pure-roll value Ixx/(q S b^2/(2V) |Clp|) = 0.062 s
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

- outcome: 10 s time limit at t = 10.01 s
- maximum altitude 19.9 m at t = 3.48 s
- alpha max 11.0 deg at t = 0.27 s
  (CLmax alpha is 13 deg in the model)
- airspeed 6.2 .. 22.9 m/s, at the end 14.5 m/s
- bank angle -146 .. +0 deg

The aircraft stays airborne for the full 10 s with neutral controls and no aerodynamic stall (alpha_max 11.0 deg, below the 13 deg CLmax alpha), but the launch is not controlled: with the elevator at 0 deg (3.0 deg above the trim deflection) and T/W = 0.51 at 11 m/s the aircraft pitches up (theta -72 to +77 deg) and tumbles; the bank angle runs from -146 to +0 deg. This is a pitch-trim problem, not an aerodynamic one.

![hand launch, neutral](hand_launch.png)

### 4b. Fixed aileron trim cancelling the motor torque

At 11 m/s, full throttle, alpha = 5 deg the propeller turns
9067 rpm, produces a thrust of
4.54 N (T/W = 0.51) and a rolling
moment L = -0.1013 lb ft.  With Cl_da = -0.3858 /rad the
fixed aileron trim that cancels it is +0.748 deg
(applied at t = 0 and held; the linear moment balance is exact, and the
0.03 s servo lag leaves about 1 % of L0 while the elevons settle).
All other controls neutral.

- outcome: 10 s time limit at t = 10.01 s
- maximum altitude 19.9 m at t = 3.50 s
- alpha max 11.0 deg at t = 0.27 s
- airspeed 6.3 .. 22.1 m/s, at the end 19.2 m/s
- bank angle +0 .. +113 deg

The trim removes the rolling moment at release (L0 = -0.1013
lb ft without it, about 1 % during the servo lag with it) and removes the
initial left roll.  It does not make the launch controlled: the elevator is
still at neutral (0 deg, 3.0 deg above the trim deflection) and T/W =
0.51 at full throttle, so the aircraft pitches up
(theta -49 to +73 deg) and
tumbles, with the bank running from +0 to
+113 deg.  Both launches stay airborne for the full 10 s,
but this is not a usable launch.  A realistic launch needs the elevator trim
(+3.0 deg) as well; the aileron trim only makes the first tenths of a second
torque-neutral.

![hand launch, aileron trim](hand_launch_ailtrim.png)

## 5. Glide, throttle 0

Steady glide trim at 13 m/s (3-DOF: udot = wdot = qdot = 0, alpha, theta and
elevator free):

- alpha 5.71 deg, theta -1.48 deg, gamma -7.19 deg
- elevator 3.06 deg TE down, aileron -0.01 deg
- trim glide ratio cot(gamma) = 1/tan|gamma| = 7.93

Dynamic glide from 30 m (last 6 s of a 10 s run):

- sink rate 1.602 m/s
- horizontal ground speed 12.74 m/s
- glide ratio 7.95, alpha 5.71 deg
- altitude 30.0 -> 14.4 m, airspeed at the end
  12.78 m/s

The trim and dynamic values agree, as expected for an aircraft started exactly
on the trim. At throttle 0 the propeller windmills: the rpm table follows the
airspeed (3234 rpm at the end of the run) and the thrust table is
slightly negative, so the propeller drag is included. The glide ratio is
therefore 7.95, lower than the drag-polar value; the earlier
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
   gives -0.01428 1/s (t_half 48.5 s, AVL 49.9 s),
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
