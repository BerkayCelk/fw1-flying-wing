"""FW-1 pod: outer body, internal bays, bottom hatch, GPS pocket, alignment pins.

Pure FreeCAD Part API.  Units mm, body axes: x aft, y right, z up.
Origin = wing root leading edge at the symmetry plane.
"""
import math
import os

import Part
from FreeCAD import Vector

PROJECT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AIRFOIL = os.path.join(PROJECT, "analysis", "airfoils", "s5010.dat")
AIRFOIL_SCALE = 247.6  # mm, root chord

# (x, width, z_bottom, z_top) -- rounded-rectangle sections
# D25: flat pod bottom at z=-37
# D27: tail extended to x=250; the last two sections close onto the wing
#       trailing-edge region (was a single section at x=215)
# D28: flat bottom to x=235 (the battery bay rear wall at 235) so that the
#       battery at x=179 and HATCH_R (to 233) sit fully on the floor
SECTIONS = [
    (-70.0, 28.0, -24.0, 0.0),
    (-50.0, 50.0, -37.0, 2.0),
    (-20.0, 58.0, -37.0, 2.0),
    (43.0, 58.0, -37.0, 0.0),
    (195.0, 58.0, -37.0, 0.0),
    (235.0, 58.0, -37.0, 0.0),
    (250.0, 26.0, -10.0, 0.0),
]

# D27: hatch split into a front and a rear plate (both LW-PLA), each clipped
# to the pod bottom (1.6 mm thick after the clip)
HATCH_F_BOX = (-50.0, 40.0, -24.0, 24.0, -40.0, -35.4)
HATCH_R_BOX = (40.0, 233.0, -24.0, 24.0, -40.0, -35.4)

# thumbscrew points (D25): boss D9 x 8 mm up from the hatch top face
# D27: four thumbscrews, two per hatch plate
# D28: (20, 21) -> (20, 22) for a 1.5 mm boss wall to the y=16 bay wall
THUMBSCREWS = [(-48.5, 0.0), (20.0, 22.0), (110.0, 23.0), (205.0, 23.0)]

# D28: POD split into POD_F (x < 100) and POD_R (x >= 100), glued butt joint
POD_SPLIT_X = 100.0

# FC M2 bosses: (x, y) = (-20 +/- 12.5, +/- 12.5)
FC_BOSSES = [(-32.5, 12.5), (-32.5, -12.5), (-7.5, 12.5), (-7.5, -12.5)]

# alignment pins: (x, y, pod top z)
PINS = [(110.0, -26.0, -1.755), (110.0, 26.0, -1.755), (200.0, 0.0, 0.0)]
PIN_R = 1.65  # diameter 3.3


# ---------------------------------------------------------------- primitives
def box(x0, x1, y0, y1, z0, z1):
    return Part.makeBox(x1 - x0, y1 - y0, z1 - z0, Vector(x0, y0, z0))


def cyl(x, y, z0, z1, r):
    return Part.makeCylinder(r, z1 - z0, Vector(x, y, z0), Vector(0, 0, 1))


def fuse_all(shapes):
    shapes = list(shapes)
    if not shapes:
        return None
    out = shapes[0]
    for s in shapes[1:]:
        out = out.fuse(s)
    return out


# ------------------------------------------------------------ outer sections
def corner_radius(w, zb, zt):
    return min(8.0, w / 4.0, (zt - zb) / 4.0)


def section_wire(x, w, zb, zt):
    """Closed rounded rectangle in the plane x = const (4 lines + 4 arcs)."""
    r = corner_radius(w, zb, zt)
    hw = w / 2.0

    def p(y, z):
        return Vector(x, y, z)

    def arc(cy, cz, u0, u1):
        # quarter arc from direction u0 to u1, through the 45-degree point
        k = r / math.sqrt(2.0)
        s = p(cy + r * u0[0], cz + r * u0[1])
        e = p(cy + r * u1[0], cz + r * u1[1])
        m = p(cy + k * (u0[0] + u1[0]), cz + k * (u0[1] + u1[1]))
        return Part.Arc(s, m, e).toShape()

    edges = [
        Part.makeLine(p(-hw + r, zt), p(hw - r, zt)),        # top
        arc(hw - r, zt - r, (0.0, 1.0), (1.0, 0.0)),         # top-right
        Part.makeLine(p(hw, zt - r), p(hw, zb + r)),         # right
        arc(hw - r, zb + r, (1.0, 0.0), (0.0, -1.0)),        # bottom-right
        Part.makeLine(p(hw - r, zb), p(-hw + r, zb)),        # bottom
        arc(-hw + r, zb + r, (0.0, -1.0), (-1.0, 0.0)),      # bottom-left
        Part.makeLine(p(-hw, zb + r), p(-hw, zt - r)),       # left
        arc(-hw + r, zt - r, (-1.0, 0.0), (0.0, 1.0)),       # top-left
    ]
    return Part.Wire(Part.sortEdges(edges)[0])


def loft_sections(step=2.0):
    """Given stations + linearly interpolated stations every ~step mm.

    FreeCAD's 6-station smooth loft (ruled=False) diverges wildly (y +-57,
    z -87) because of the uneven station spacing; the densified smooth loft
    passes through every given station and stays within ~1 mm of the body.
    D27: the 230 -> 250 tail taper (width 58 -> 26 over 20 mm) diverges at
    a 5 mm step (bbox grows to y +-171); 2 mm stations keep it within the
    sections (y +-29.3, z -37.5..2.0).
    """
    out = []
    for a, b in zip(SECTIONS, SECTIONS[1:]):
        n = max(1, int(math.ceil((b[0] - a[0]) / step)))
        for i in range(n):
            t = i / float(n)
            out.append(tuple(a[j] + (b[j] - a[j]) * t for j in range(4)))
    out.append(SECTIONS[-1])
    return out


def pod_raw():
    """Lofted outer body before any cut (POD_RAW)."""
    wires = [section_wire(*s) for s in loft_sections()]
    return Part.makeLoft(wires, solid=True, ruled=False, closed=False)


# --------------------------------------------------------- centre approx (test)
def airfoil_points(scale=AIRFOIL_SCALE):
    """Selig .dat -> [(x, z)] in mm, skipping the header line."""
    pts = []
    with open(AIRFOIL) as f:
        lines = f.readlines()
    for line in lines[1:]:
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            a, b = float(parts[0]), float(parts[1])
        except ValueError:
            continue
        pts.append((a * scale, b * scale))
    if len(pts) > 1 and abs(pts[0][0] - pts[-1][0]) < 1e-6 \
            and abs(pts[0][1] - pts[-1][1]) < 1e-6:
        pts.pop()
    return pts


def center_approx(y0=-60.0, y1=60.0):
    """Root airfoil prism (TEST ONLY stand-in for the centre section)."""
    pts = airfoil_points()
    vs = [Vector(a, y0, b) for a, b in pts]
    wire = Part.makePolygon(vs, True)
    return Part.Face(wire).extrude(Vector(0.0, y1 - y0, 0.0))


# ------------------------------------------------------------------ cutters
def bay_cutters():
    """Internal bays, all boxes x0..x1, y0..y1, z0..z1."""
    return {
        "battery": box(43, 235, -23, 16, -34.5, -6.5),
        "esc": box(130, 192, 18, 28, -34.5, -6.5),
        "fc": box(-42, 2, -16, 16, -34.5, -16.8),
        "passage": box(2, 43, -16, 16, -34.5, -16.8),
    }


def camera_cut():
    """19.4 x 19.4 x 20 box, front face at x=-70, 15 deg nose-up about y
    through (x=-60, z=-12)."""
    b = box(-70, -50, -9.7, 9.7, -21.7, -2.3)
    b.rotate(Vector(-60, 0, -12), Vector(0, 1, 0), 15.0)
    return b


def gps_cut():
    """GPS pocket (centre side) + access hole into the pod (z -10..-4.6)."""
    pocket = box(21, 41, -10.2, 10.2, -4.6, 11.0)
    access = box(21, 41, -10.2, 10.2, -10.0, -4.6)
    return pocket.fuse(access)


def gps_access_cut():
    return box(21, 41, -10.2, 10.2, -10.0, -4.6)


def _boss(x, y):
    return cyl(x, y, -34.5, -30.5, 3.0)


def _boss_hole(x, y):
    return cyl(x, y, -34.5, -30.3, 0.9)


def _lower_z(x_mm):
    """Airfoil lower-surface z (mm) at chord position x_mm (Selig coords)."""
    pts = airfoil_points()
    # lower surface = points from the trailing edge back to the leading edge
    # (Selig files list upper TE->LE then lower LE->TE); take min z per x bin
    best = None
    for i in range(len(pts) - 1):
        (x0, z0), (x1, z1) = pts[i], pts[i + 1]
        if min(x0, x1) - 1e-9 <= x_mm <= max(x0, x1) + 1e-9:
            if abs(x1 - x0) < 1e-12:
                z = min(z0, z1)
            else:
                z = z0 + (z1 - z0) * (x_mm - x0) / (x1 - x0)
            if best is None or z < best:
                best = z
    return 0.0 if best is None else best


def pin_holes_cut():
    """Centre-section side of the alignment pins (8 mm up from its lower
    surface, diameter 3.3).  Returns a compound of 3 cylinders."""
    holes = []
    for (x, y, _zt) in PINS:
        zl = _lower_z(x)
        holes.append(cyl(x, y, zl - 0.5, zl + 8.0, PIN_R))
    return Part.Compound(holes)


def _pod_after_bays(center_solids):
    pod = pod_raw()
    cs = list(center_solids or [])
    if cs:
        pod = pod.cut(fuse_all(cs))
    bays = bay_cutters()
    for key in ("battery", "esc", "fc", "passage"):
        pod = pod.cut(bays[key])
    for (x, y) in FC_BOSSES:
        pod = pod.fuse(_boss(x, y))
    for (x, y) in FC_BOSSES:
        pod = pod.cut(_boss_hole(x, y))
    pod = pod.cut(camera_cut())
    pod = pod.cut(gps_access_cut())
    return pod


def _hatch_from(pod_after_bays, hatch_box):
    plate = pod_after_bays.common(box(*hatch_box))
    for (x, y) in THUMBSCREWS:
        plate = plate.cut(cyl(x, y, -38.0, -35.0, 1.7))  # 3.4 through hole
    return plate


def bottom_z(x_mm):
    """Pod outer bottom z at x (linear between SECTIONS stations)."""
    secs = SECTIONS
    if x_mm <= secs[0][0]:
        return secs[0][2]
    for a, b in zip(secs, secs[1:]):
        if a[0] <= x_mm <= b[0]:
            t = (x_mm - a[0]) / (b[0] - a[0])
            return a[2] + (b[2] - a[2]) * t
    return secs[-1][2]


def split_body(pod, x=POD_SPLIT_X):
    """D28: split a finished pod into POD_F (x < x) and POD_R (x >= x)."""
    big = 400.0
    front = pod.cut(box(x, x + big, -big, big, -big, big))
    rear = pod.cut(box(x - big, x, -big, big, -big, big))
    return front, rear


# ------------------------------------------------------------------ public
def pod_body(center_solids=None):
    """POD: lofted body cut by the given centre solids, with all bays,
    hatch openings, thumbscrew bosses and alignment pin holes applied."""
    pod = _pod_after_bays(center_solids)
    pod = pod.cut(box(*HATCH_F_BOX))
    pod = pod.cut(box(*HATCH_R_BOX))
    for (x, y) in THUMBSCREWS:
        pod = pod.fuse(cyl(x, y, -35.4, -27.4, 4.5))    # thumbscrew boss D9
        pod = pod.cut(cyl(x, y, -36.0, -29.4, 2.0))     # D4.0 x 6 heat-set
    for (x, y, zt) in PINS:
        pod = pod.cut(cyl(x, y, zt - 8.0, zt + 0.5, PIN_R))
    return pod


def hatch_front(center_solids=None):
    """Front bottom hatch plate (LW-PLA): x -50..40 + thumbscrew holes."""
    return _hatch_from(_pod_after_bays(center_solids), HATCH_F_BOX)


def hatch_rear(center_solids=None):
    """Rear bottom hatch plate (LW-PLA): x 40..233 + thumbscrew holes."""
    return _hatch_from(_pod_after_bays(center_solids), HATCH_R_BOX)
