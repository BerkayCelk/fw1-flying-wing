#!/usr/bin/env python3
"""FW-1 motor mount: PETG firewall + centre-section saddle + motor plate.

Geometry (mm; x aft, y right, z up; origin = root LE at the symmetry plane):

  MOTOR_MOUNT  fixed, bonded/bolted to the centre section.
    FIREWALL   O cad.firewall_dia_mm (48) x 4 disc, x = cad.firewall_x_mm,
               on the thrust line; O10 through-hole along the thrust line,
               8 mm into the saddle; O25 x 3.5 deep clearance pocket on the
               aft face; 4 x O4.0 x 6 deep heat-set insert holes at r =
               cad.motor_plate_bolt_r_mm, 0/90/180/270 deg.
    SADDLE     box x 205..firewall front, y -20..+20, z = (min lower-surface
               z - 2.0) .. (max upper-surface z + 2.0) over that footprint,
               fused to the firewall and cut with CENTER_R + CENTER_L so it
               conforms to the wing; 2 x O3.2 vertical through-holes at
               x=242 (D27), y=+-12.
    Web        y=0 slab, 4 mm thick, added only if the wing cut splits the
               part (keeps it a single solid).
  MOTOR_PLATE  removable, x = cad.motor_plate_x_mm, O48 x 4 disc:
               4 radial M3 slots at 45/135/225/315 (3.2 wide, r 8.0..9.5),
               O10 centre hole and 4 x O3.4 holes at r = 18.0 (0/90/180/270),
               all through.

Saddle footprint, disc sizes, slot and hole sizes are the task values and
are not in params.yaml; everything else is read from params.yaml.

Integrator:
    import fw1_mount
    mount, plate, refs = fw1_mount.build_motor_mount(
        center_r, center_l, params)
    # refs["MOTOR"], refs["PROP_DISC"] are the reference bodies
"""

import math
import os
import sys

import FreeCAD
import Part

CAD_DIR = os.path.dirname(os.path.abspath(__file__))
if CAD_DIR not in sys.path:
    sys.path.insert(0, CAD_DIR)

import fw1_lib as L  # noqa: E402

# task values (not in params.yaml)
FIREWALL_T_MM = 4.0            # firewall_x_mm span, checked below
FIREWALL_HOLE_D_MM = 10.0
FIREWALL_HOLE_INTO_SADDLE_MM = 8.0
POCKET_D_MM = 25.0
POCKET_DEPTH_MM = 3.5
INSERT_D_MM = 4.0
INSERT_DEPTH_MM = 6.0
MOTOR_PLATE_T_MM = 4.0         # motor_plate_x_mm span, checked below
PLATE_SCREW_D_MM = 3.4
SADDLE_X0_MM = 205.0
SADDLE_HALF_Y_MM = 20.0
SADDLE_SKIN_MM = 2.0
BOLT_HOLE_D_MM = 3.2
BOLT_X_MM = 242.0              # D27: aft of the battery bay (bay rear 235)
BOLT_Y_MM = 12.0
SLOT_W_MM = 3.2
SLOT_R_MM = (8.0, 9.5)         # O16 .. O19 bolt circles
SLOT_ANGLES_DEG = (45.0, 135.0, 225.0, 315.0)
PLATE_BOLT_ANGLES_DEG = (0.0, 90.0, 180.0, 270.0)
WEB_X_MM = (246.0, 251.5)
WEB_T_MM = 4.0
PROP_DISC_T_MM = 1.0


def _vec(x, y, z):
    return FreeCAD.Vector(x, y, z)


def _box(x0, x1, y0, y1, z0, z1):
    """Axis-aligned solid box."""
    return Part.makeBox(x1 - x0, y1 - y0, z1 - z0, _vec(x0, y0, z0))


def thrust_line_z(wing):
    """z of the thrust line: root-section camber mid-point at x = c_root - 2.

    The root station has zero twist, so the camber mid-point is the local
    chord line; this is the fallback the task allows.
    """
    xc = (wing.c_root - 2.0) / wing.c_root
    return float(wing.mid_point(0.0, xc).z)


def saddle_z_range(wing, x0, x1, y_half, nx=24, ny=10):
    """Min lower-surface z and max upper-surface z over an x-y footprint."""
    z_lo, z_hi = 1e9, -1e9
    for i in range(ny + 1):
        y = -y_half + 2.0 * y_half * i / ny
        for j in range(nx + 1):
            x = x0 + (x1 - x0) * j / nx
            xc = wing.chord_frac_at_x(y, x)
            z_lo = min(z_lo, float(wing.surface_point(y, xc, -1).z))
            z_hi = max(z_hi, float(wing.surface_point(y, xc, 1).z))
    return z_lo, z_hi


def _radial_slot(angle_deg, x0, x1, z_axis):
    """Radial slot tool through the firewall: width 3.2, radius 8.0..9.5.

    The slot is a box in the local frame (tangential y, radial z), rotated
    about the x axis so local +z points along (0, cos a, sin a).
    """
    r0, r1 = SLOT_R_MM
    box = Part.makeBox(x1 - x0, SLOT_W_MM, r1 - r0,
                       _vec(x0, -0.5 * SLOT_W_MM, r0))
    phi = math.radians(angle_deg) - 0.5 * math.pi
    box.rotate(_vec(0, 0, 0), _vec(1, 0, 0), math.degrees(phi))
    box.translate(_vec(0, 0, z_axis))
    return box


def _polar(radius, angle_deg, z_axis):
    """(y, z) of a point at radius/angle (from +y) around the thrust line."""
    a = math.radians(angle_deg)
    return radius * math.cos(a), z_axis + radius * math.sin(a)


def build_firewall(params, z_axis):
    """O cad.firewall_dia_mm x 4 firewall disc (features cut after the fuse)."""
    cad = params["cad"]
    x0, x1 = [float(v) for v in cad["firewall_x_mm"]]
    if abs((x1 - x0) - FIREWALL_T_MM) > 1e-6:
        raise ValueError("firewall_x_mm span %.3f != %.1f mm" %
                         (x1 - x0, FIREWALL_T_MM))
    dia = float(cad["firewall_dia_mm"])
    return L.cylinder(0.5 * dia, _vec(x0, 0, z_axis),
                      _vec(x1, 0, z_axis))


def build_motor_plate(params, z_axis):
    """Removable MOTOR_PLATE: O cad.motor_plate_dia_mm disc, features through."""
    cad = params["cad"]
    x0, x1 = [float(v) for v in cad["motor_plate_x_mm"]]
    if abs((x1 - x0) - MOTOR_PLATE_T_MM) > 1e-6:
        raise ValueError("motor_plate_x_mm span %.3f != %.1f mm" %
                         (x1 - x0, MOTOR_PLATE_T_MM))
    if abs(x0 - float(cad["firewall_x_mm"][1])) > 1e-6:
        raise ValueError("motor plate front %.2f != firewall aft %.2f" %
                         (x0, float(cad["firewall_x_mm"][1])))
    plate = L.cylinder(0.5 * float(cad["motor_plate_dia_mm"]),
                       _vec(x0, 0, z_axis), _vec(x1, 0, z_axis))
    for ang in SLOT_ANGLES_DEG:
        plate = plate.cut(_radial_slot(ang, x0 - 1.0, x1 + 1.0, z_axis))
    plate = plate.cut(L.cylinder(0.5 * FIREWALL_HOLE_D_MM,
                                 _vec(x0 - 1.0, 0, z_axis),
                                 _vec(x1 + 1.0, 0, z_axis)))
    r = float(cad["motor_plate_bolt_r_mm"])
    for ang in PLATE_BOLT_ANGLES_DEG:
        y, z = _polar(r, ang, z_axis)
        plate = plate.cut(L.cylinder(0.5 * PLATE_SCREW_D_MM,
                                     _vec(x0 - 1.0, y, z),
                                     _vec(x1 + 1.0, y, z)))
    return plate


def build_motor_mount(center_r, center_l, params):
    """Build MOTOR_MOUNT, MOTOR_PLATE and the reference bodies.

    center_r / center_l: the finished centre-section parts (right and its
    mirror).  They are used only as cutting tools, so the saddle conforms to
    the wing.
    Returns (mount_shape, plate_shape, refs) with
    refs = {"MOTOR": ..., "PROP_DISC": ...}.
    """
    wing = L.Wing(params)
    cad = params["cad"]
    x_fw = [float(v) for v in cad["firewall_x_mm"]]
    z_t = thrust_line_z(wing)

    # -- saddle box (aft end = firewall front) ---------------------------
    sx0, sx1 = SADDLE_X0_MM, x_fw[0]
    z_lo, z_hi = saddle_z_range(wing, sx0, sx1, SADDLE_HALF_Y_MM)
    z0, z1 = z_lo - SADDLE_SKIN_MM, z_hi + SADDLE_SKIN_MM
    saddle = _box(sx0, sx1, -SADDLE_HALF_Y_MM, SADDLE_HALF_Y_MM, z0, z1)
    print("MOTOR_MOUNT: thrust line z %.3f; saddle x %.1f..%.1f, z %.3f.."
          "%.3f (surface %.3f..%.3f)" %
          (z_t, sx0, sx1, z0, z1, z_lo, z_hi))

    # -- firewall fused to the saddle, then conform to the wing ----------
    body = saddle.fuse(build_firewall(params, z_t))
    body = body.cut(center_r)
    body = body.cut(center_l)

    # single-solid fallback: 4 mm web at y=0, aft of the TE
    if len(body.Solids) != 1:
        print("MOTOR_MOUNT: %d solids after the wing cut; adding the y=0 web"
              % len(body.Solids))
        web = _box(WEB_X_MM[0], WEB_X_MM[1], -0.5 * WEB_T_MM,
                   0.5 * WEB_T_MM, z0, z1)
        body = body.fuse(web).cut(center_r).cut(center_l)

    # -- firewall features, cut AFTER the fuse (through the saddle block) -
    x_aft = x_fw[1]
    hole_x0 = x_aft - (FIREWALL_T_MM + FIREWALL_HOLE_INTO_SADDLE_MM)
    body = body.cut(L.cylinder(
        0.5 * FIREWALL_HOLE_D_MM, _vec(hole_x0, 0, z_t),
        _vec(x_aft + 1.0, 0, z_t)))
    body = body.cut(L.cylinder(
        0.5 * POCKET_D_MM, _vec(x_aft - POCKET_DEPTH_MM, 0, z_t),
        _vec(x_aft + 1.0, 0, z_t)))
    r_insert = float(cad["motor_plate_bolt_r_mm"])
    for ang in PLATE_BOLT_ANGLES_DEG:
        y, z = _polar(r_insert, ang, z_t)
        body = body.cut(L.cylinder(
            0.5 * INSERT_D_MM, _vec(x_aft - INSERT_DEPTH_MM, y, z),
            _vec(x_aft + 1.0, y, z)))

    # -- M3 through-holes through saddle + wing (z direction) ------------
    z_tool0, z_tool1 = z0 - 1.0, z1 + 1.0
    for y in (-BOLT_Y_MM, BOLT_Y_MM):
        body = body.cut(L.cylinder(
            0.5 * BOLT_HOLE_D_MM, _vec(BOLT_X_MM, y, z_tool0),
            _vec(BOLT_X_MM, y, z_tool1)))

    L.expect_valid(body, "MOTOR_MOUNT")

    # -- removable motor plate -------------------------------------------
    plate = build_motor_plate(params, z_t)
    L.expect_valid(plate, "MOTOR_PLATE")

    # -- reference bodies ------------------------------------------------
    motor = params["components"]["motor"]
    m_r = 0.5 * float(motor["dia_mm"])
    m_len = float(motor["len_mm"])
    x_plate_aft = float(cad["motor_plate_x_mm"][1])
    motor_shape = L.cylinder(m_r, _vec(x_plate_aft, 0, z_t),
                             _vec(x_plate_aft + m_len, 0, z_t))
    L.expect_valid(motor_shape, "MOTOR")

    x_prop = float(cad["x_prop_mm"])
    half_t = 0.5 * PROP_DISC_T_MM
    prop_shape = L.cylinder(0.5 * float(cad["prop_dia_mm"]),
                            _vec(x_prop - half_t, 0, z_t),
                            _vec(x_prop + half_t, 0, z_t))
    L.expect_valid(prop_shape, "PROP_DISC")

    refs = {"MOTOR": motor_shape, "PROP_DISC": prop_shape}
    return body, plate, refs
