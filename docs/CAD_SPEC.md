# FW-1 CAD specification (Phase C/D) — orchestrator decisions

All numbers come from `params.yaml` (geometry, components, constraints, cad). Never hard-code a
dimension in a generator script; add it to `params.yaml` → `cad:` if missing and say so in the report.

## 1. Tooling & files
- Generator: `cad/fw1_build.py`, run headless: `tools/freecadcmd cad/fw1_build.py` (FreeCAD 1.1.4).
  Shared helpers in `cad/fw1_lib.py` (airfoil load, planform functions, section placement, loft, checks).
- Output document: `cad/FW1.FCStd`. One FreeCAD object per manufacturable part (Part::Feature with a
  valid Solid), named exactly as in §6. Plus a read-only Spreadsheet `Params` mirroring params.yaml.
- Units mm. Axes: x aft, y right (starboard), z up, origin = root LE at symmetry plane.
- Build the RIGHT side only; the left side is produced with `Shape.mirror(Vector(0,0,0), Vector(0,1,0))`
  of the finished right part. Never model left parts independently.

## 2. Wing surface definition
- Airfoil S5010 from `analysis/airfoils/s5010.dat` (Selig). Close the TE: enforce a finite TE thickness
  `cad.te_thickness_mm` (0.6 mm) by thickening the last 15 % chord linearly — no zero-thickness edges.
- Section at span station y: chord c(y) linear root→tip, LE x = |y|·tan(sweep_le), dihedral 0,
  twist θ(y) = −washout·(y/semispan) applied about the local quarter-chord point (nose down at tip).
- Sections built as closed BSpline wires (interpolate ~120 points, cosine-spaced), lofted with
  `Part.makeLoft([...], solid=True, ruled=False)` between ≥ 2 stations per part (add intermediate
  stations every ≤ 60 mm so twist is followed). Every loft must give `isValid()` and one Solid.

## 3. Structure & split (right half)
- Centre section: y ∈ [0, cad.center_half_width_mm] (both halves are ONE printed part per side:
  `CENTER_R`, mirrored `CENTER_L`, glued at the symmetry plane).
- Outer wing half = segments between the centre section and the tip, split at stations listed in
  `cad.split_stations_mm` (chosen so each segment fits the print envelope, see §7). Segments are glued
  permanently into one wing half; the wing half is REMOVABLE from the centre section.
- Main spar: carbon tube OD `cad.spar_od_mm` (8) ID 6, straight in each half along the line
  x_sp(y) = x_LE(y) + cad.spar_chord_frac·c(y) (0.28), from the centre-section root face to
  y = semispan − 40. Tunnel diameter = OD + cad.fit_clearance_mm (0.3). Tunnel must stay fully inside
  the skin with ≥ 1.2 mm material at every station (check).
- Spar joiner (centre): solid PETG V-block `SPAR_JOINER` (printed 100 % infill) embedded in the
  centre section across the symmetry plane: two straight legs, each coaxial with that side's spar line,
  cross-section cad.joiner_section_mm (22 wide × 18 high), socket depth cad.joiner_socket_mm (55)
  for the tube. The centre section gets a matching pocket (+0.3 mm clearance).
- Alignment/anti-rotation pin: carbon rod Ø4 at x = x_LE + 0.62·c at the centre/wing interface,
  20 mm into each side; between glued outer segments two Ø3 pins (at 0.12 c and 0.62 c), 10 mm each side.
- Retention of each wing half: one M3 nylon bolt through a boss in the centre-section root rib into a
  heat-set insert boss in the wing root rib, located at 0.45 c, bosses Ø9.
- Joint ribs: every split face gets a 1.6 mm solid rib (fused to the part) so slicer prints a closed face.

## 4. Control surfaces
- Elevon span y from `geometry.elevon_y_start` to `geometry.elevon_y_end` (from params, fractions of
  semispan), chord fraction `geometry.elevon_chord_frac` of local chord.
- Hinge: TOP-SURFACE TAPE HINGE (decision D13). Hinge axis = straight line through the upper-surface
  points at x/c = 1 − chord_frac at the inboard and outboard elevon stations.
- Wing panel: material aft of the hinge line removed over the elevon span (cut solid built from the
  hinge line, extending beyond the surfaces), leaving a vertical-ish face.
- Elevon part: the aft portion of the airfoil loft, with its LE face beveled on the LOWER side
  (V-bevel, apex at the hinge line, bevel angle cad.elevon_bevel_deg = 30°) and a gap
  cad.hinge_gap_mm (1.0) to the wing face. End gaps 1.5 mm at inboard/outboard ends.
- Elevon must be split into pieces ≤ envelope (§7); pieces joined by an internal Ø3 carbon rod
  (tunnel Ø3.3 along the elevon at 40 % of elevon chord).
- Control horn boss on the elevon lower surface at the servo station; servo pocket in the wing (lower
  side open) for ES08MA II lying flat (11.5 mm through thickness): pocket = body dims + 0.5 mm per side,
  plus lead channel to the root. Servo station y = 0.35·semispan.

## 5. Other parts
- Fins `FIN_R/L`: symmetric NACA 0008, root at wing tip upper surface, dims from `geometry.fin`; fused
  root rib with 2 Ø3 pin holes into the wing tip segment.
- Nose pod `POD`: separate part ahead of / under the centre section (x from cad.pod_x_front to
  cad.pod_x_rear), houses battery tray (internal bay battery dims_max + 2 mm, slide ±20 mm), camera
  mount at nose (19×19 opening, tilt 15° up), FC (25×25 M2 pattern) and GPS on top. Top hatch `HATCH`
  (separate part) over battery+FC, magnet pockets Ø6×3 at 4 corners.
- Motor mount `MOTOR_MOUNT`: firewall plate + standoff at the centre-section TE, X2212 cross pattern
  (cad.motor_bolt_pattern_mm, verify on part), thrust line parallel to x, prop plane at
  x ≥ max over |y| ≤ prop radius of TE(y) + 15 mm (decision D11).
- ESC bay in centre section (60×25×8 + 2 mm), cooling slot 30×8 on the bottom.

## 6. Part names
CENTER_R, CENTER_L, SPAR_JOINER, WING_R_S1..Sn, WING_L_S1..Sn, ELEVON_R_1..m, ELEVON_L_1..m,
FIN_R, FIN_L, POD, HATCH, MOTOR_MOUNT. Non-printed reference bodies (not exported to STL) in a group
`REF`: SPAR_TUBE_R/L, PIN rods, BATTERY, SERVO_R/L, MOTOR, PROP_DISC, FC, GPS, CAMERA, ESC.

## 7. Manufacturing constraints (P1S)
- Each printed part must fit cad.envelope_mm (240×240×240) in a printable orientation: wing/elevon
  segments standing on their inboard face (span along +Z); search rotation about Z in 5° steps for
  XY fit; report chosen orientation.
- Material: LW-PLA for skins (print 1–2 walls 0.45 mm, 0–5 % gyroid), PETG 100 % for SPAR_JOINER and
  MOTOR_MOUNT, PLA for HATCH/POD as specified in params.cad.materials.
- Min wall 0.45 mm (skins, slicer-defined), ≥ 1.2 mm around tunnels/bosses (modelled).

## 8. Validation (Phase E) — scripted in `cad/fw1_validate.py`, results to docs/VALIDATION.md
1. All objects recompute; every printed part `isValid()`, exactly 1 Solid, volume > 0, no
   self-intersections (`Shape.check(True)` raises nothing).
2. Pairwise interference of all printed parts AND reference bodies that should not touch:
   common-volume ≤ 0.5 mm³ (report all pairs > 0).
3. Mirror symmetry: for every L/R pair, `R.mirror(...)` vs `L` → symmetric difference volume ≈ 0.
4. Elevon kinematics: rotate each elevon about its hinge axis −25…+25° in 5° steps; interference with
   the wing ≤ 0.5 mm³ at every angle.
5. Spar tunnel continuity: a cylinder of tube OD along each spar line from root face to its end
   intersects no printed solid except where the tunnel is (common volume with the parts ≈ 0).
6. Envelope fit per part (§7).
7. Mass: printed part mass = area·t_wall_eff·ρ + volume·infill·ρ (parameters per material in
   params.cad.print_settings) — NOT solid volume × density; plus tubes/rods/hardware/electronics from
   params. CG of each item at its own centroid; total mass and CG x vs target x_cg (SM from params).
8. Prop clearance ≥ 15 mm to every printed part; battery tray range gives SM within 6–10 %.
9. Aero re-check: measured planform (area, span, MAC, sweep) from the CAD vs params (< 1 % deviation).

## 9. Export (Phase F)
- `export/step/<PART>.step` and `export/stl/<PART>.stl` for every printed part (STL: linear deflection
  0.05 mm, angular 0.2 rad, printed orientation applied), plus `export/step/FW1_assembly.step`.
- `docs/BOM.md`, `docs/ASSEMBLY.md` (step-by-step, with print settings table), `docs/VALIDATION.md`.
