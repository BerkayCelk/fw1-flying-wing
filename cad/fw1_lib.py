"""Shared helpers for the FW-1 FreeCAD generators (docs/CAD_SPEC.md).

Runs inside FreeCAD's bundled Python (FreeCAD 1.1.4, tools/freecadcmd).
FreeCAD 1.1.4 ships PyYAML, so params.yaml is read directly (no JSON export
needed); see load_params().

All dimensions are mm, all masses are g, all volumes mm^3.
Body axes: x aft, y right, z up; origin = root LE at the symmetry plane.
"""

import math
import os

import numpy as np

import FreeCAD
import Part
import yaml

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PARAMS_PATH = os.path.join(REPO_ROOT, "params.yaml")
AIRFOIL_DIR = os.path.join(REPO_ROOT, "analysis", "airfoils")

# spec section 2 constants (fallbacks if the params keys are absent)
DEFAULT_TE_BLEND_FRAC = 0.15   # "last 15 % chord"
DEFAULT_AIRFOIL_POINTS = 120   # "~120 cosine-spaced points"


# ---------------------------------------------------------------------------
# parameters
# ---------------------------------------------------------------------------
def load_params(path=None):
    """Load params.yaml (PyYAML is present in FreeCAD 1.1.4's Python)."""
    with open(path or PARAMS_PATH, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


# ---------------------------------------------------------------------------
# airfoil
# ---------------------------------------------------------------------------
def read_selig(path):
    """Read a Selig-format coordinate file -> list of (x/c, z/c)."""
    pts = []
    with open(path, "r", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    for line in lines[1:]:
        fields = line.split()
        if len(fields) >= 2:
            try:
                pts.append((float(fields[0]), float(fields[1])))
            except ValueError:
                pass
    if len(pts) < 10:
        raise ValueError("airfoil file %s has too few points" % path)
    return pts


class Airfoil:
    """Selig airfoil resampled to a cosine-spaced closed contour.

    ``profile`` is a list of (x/c, z/c, side); side = +1 on the upper
    surface and -1 on the lower surface.  The finite trailing-edge
    thickness is *not* stored here because it is an absolute mm value that
    depends on the local chord; Wing.section_points() adds it.

    Points are cosine spaced in x, dense at LE and TE, as spec section 2
    requires.  The contour starts at the upper TE point, runs over the
    upper surface to the LE, then over the lower surface back to the lower
    TE point (the 0.6 mm TE face closes the wire in Wing.section_wire).
    """

    def __init__(self, path, n_points=None, te_blend_frac=None):
        if n_points is None:
            n_points = DEFAULT_AIRFOIL_POINTS
        if te_blend_frac is None:
            te_blend_frac = DEFAULT_TE_BLEND_FRAC
        self.path = path
        self.te_blend_frac = float(te_blend_frac)
        raw = read_selig(path)

        xs = [p[0] for p in raw]
        i_le = min(range(len(xs)), key=lambda i: xs[i])
        upper = raw[:i_le + 1]     # TE -> LE (x non-increasing)
        lower = raw[i_le:]         # LE -> TE (x non-decreasing)

        ux = np.array([p[0] for p in upper])
        uz = np.array([p[1] for p in upper])
        lx = np.array([p[0] for p in lower])
        lz = np.array([p[1] for p in lower])
        order = np.argsort(ux)
        ux, uz = ux[order], uz[order]
        order = np.argsort(lx)
        lx, lz = lx[order], lz[order]

        self.ux, self.uz = ux, uz
        self.lx, self.lz = lx, lz
        self.x_le = float(min(ux[0], lx[0]))

        n_side = max(10, int(round(n_points / 2.0)))
        xc = 0.5 * (1.0 - np.cos(np.linspace(0.0, math.pi, n_side)))
        profile = []
        # upper: TE -> LE
        for x in xc[::-1]:
            if x <= self.x_le:
                profile.append((self.x_le, self._z_upper(self.x_le), 1.0))
                break
            profile.append((float(x), self._z_upper(float(x)), 1.0))
        # lower: LE -> TE, LE point already emitted above
        for x in xc:
            if x <= self.x_le:
                continue
            profile.append((float(x), self._z_lower(float(x)), -1.0))
        self.profile = profile

    @property
    def n_points(self):
        return len(self.profile)

    def _z_upper(self, x):
        return float(np.interp(x, self.ux, self.uz))

    def _z_lower(self, x):
        return float(np.interp(x, self.lx, self.lz))

    def z_upper(self, x):
        return self._z_upper(min(max(x, 0.0), 1.0))

    def z_lower(self, x):
        return self._z_lower(min(max(x, 0.0), 1.0))

    def _te_factor(self, x):
        t0 = 1.0 - self.te_blend_frac
        if x <= t0:
            return 0.0
        return min(1.0, (x - t0) / self.te_blend_frac)


# ---------------------------------------------------------------------------
# wing geometry / sections / loft
# ---------------------------------------------------------------------------
class Wing:
    """Planform, twist, section placement and lofting for params.geometry."""

    def __init__(self, params):
        self.params = params
        geo = params["geometry"]
        cad = params["cad"]
        self.span = float(geo["span_mm"])
        self.semispan = 0.5 * self.span
        self.c_root = float(geo["c_root_mm"])
        self.c_tip = float(geo["c_tip_mm"])
        self.sweep_deg = float(geo["sweep_le_deg"])
        self.washout_deg = float(geo["washout_deg"])
        self.spar_chord_frac = float(cad["spar_chord_frac"])
        self.te_thickness = float(cad["te_thickness_mm"])
        self.te_blend_frac = float(cad.get("airfoil_te_blend_frac",
                                           DEFAULT_TE_BLEND_FRAC))
        n_points = int(cad.get("airfoil_points", DEFAULT_AIRFOIL_POINTS))

        root_name = str(geo["airfoil_root"]).lower()
        tip_name = str(geo.get("airfoil_tip", root_name)).lower()
        self.airfoil_warning = None
        if tip_name != root_name:
            self.airfoil_warning = (
                "airfoil_tip=%s differs from airfoil_root=%s; this build uses "
                "the root airfoil for every station" % (tip_name, root_name))
        self.airfoil = Airfoil(os.path.join(AIRFOIL_DIR, root_name + ".dat"),
                               n_points=n_points,
                               te_blend_frac=self.te_blend_frac)

    # -- planform --------------------------------------------------------
    def chord(self, y):
        return self.c_root + (self.c_tip - self.c_root) * abs(y) / self.semispan

    def x_le(self, y):
        return abs(y) * math.tan(math.radians(self.sweep_deg))

    def twist_deg(self, y):
        # linear, tip nose-down (negative), about the local quarter chord
        return -self.washout_deg * abs(y) / self.semispan

    def quarter_chord(self, y):
        return self.x_le(y) + 0.25 * self.chord(y)

    def spar_x(self, y):
        """x of the main-spar axis at span station y (straight in x-y)."""
        return self.x_le(y) + self.spar_chord_frac * self.chord(y)

    def chord_point(self, y, frac):
        """(x, z) of the local (twisted) chord line at chord fraction frac."""
        c = self.chord(y)
        th = math.radians(self.twist_deg(y))
        dx = (frac - 0.25) * c
        return (self.quarter_chord(y) + dx * math.cos(th),
                -dx * math.sin(th))

    def chord_line_z(self, y, frac):
        """z of the local (twisted) chord line at chord fraction frac."""
        return self.chord_point(y, frac)[1]

    def surface_point(self, y, xc, side=1):
        """Point on the twisted section at chord fraction xc (side +1/-1).

        Includes the finite-TE thickness offset, so this is the same point
        that section_points() emits for the same chord fraction.
        """
        c = self.chord(y)
        th = math.radians(self.twist_deg(y))
        cq = self.quarter_chord(y)
        s = 1.0 if side >= 0 else -1.0
        zc = self.airfoil.z_upper(xc) if s > 0 else self.airfoil.z_lower(xc)
        z = zc * c + s * 0.5 * self.te_thickness * self.airfoil._te_factor(xc)
        x = self.x_le(y) + xc * c
        dx = x - cq
        return FreeCAD.Vector(cq + dx * math.cos(th) + z * math.sin(th),
                              y,
                              -dx * math.sin(th) + z * math.cos(th))

    def chord_frac_at_x(self, y, x):
        """Chord fraction whose (upper-surface) global x equals x at station y."""
        lo, hi = 0.0, 1.0
        for _ in range(60):
            m = 0.5 * (lo + hi)
            if self.surface_point(y, m, 1).x < x:
                lo = m
            else:
                hi = m
        return 0.5 * (lo + hi)

    def mid_point(self, y, xc):
        """Mid-thickness point (upper/lower average) at chord fraction xc."""
        pu = self.surface_point(y, xc, 1)
        pl = self.surface_point(y, xc, -1)
        return FreeCAD.Vector(0.5 * (pu.x + pl.x), y, 0.5 * (pu.z + pl.z))

    def section_points(self, y):
        """Closed airfoil contour at y as FreeCAD vectors (mm, body axes)."""
        c = self.chord(y)
        xle = self.x_le(y)
        th = math.radians(self.twist_deg(y))
        cos_t, sin_t = math.cos(th), math.sin(th)
        cq = xle + 0.25 * c
        out = []
        for xc, zc, side in self.airfoil.profile:
            t = self.airfoil._te_factor(xc)
            x = xle + xc * c
            z = zc * c + side * 0.5 * self.te_thickness * t
            dx = x - cq
            out.append(FreeCAD.Vector(cq + dx * cos_t + z * sin_t,
                                      y,
                                      -dx * sin_t + z * cos_t))
        return out

    def section_wire(self, y):
        """Closed wire: BSpline over upper + lower surfaces, flat TE edge.

        A single spline over the whole contour looks fine to the eye but
        OCC's face/loft builder mis-handles it (its two TE vertices are only
        te_thickness_mm apart and it has no LE vertex): measured section
        face area and loft volume came out 2 % and 22 % low.  Splitting at
        the leading edge gives the correct topology and exact volumes.
        """
        pts = self.section_points(y)
        i_le = min(range(len(pts)), key=lambda i: pts[i].x)
        upper = pts[:i_le + 1]      # upper TE -> LE
        lower = pts[i_le:]          # LE -> lower TE
        cu = Part.BSplineCurve()
        cu.interpolate(upper, False)
        cl = Part.BSplineCurve()
        cl.interpolate(lower, False)
        te_edge = Part.LineSegment(pts[-1], pts[0]).toShape()
        wire = Part.Wire([cu.toShape(), cl.toShape(), te_edge])
        if not wire.isClosed():
            raise ValueError("section wire at y=%.3f is not closed" % y)
        return wire

    def station_list(self, y_a, y_b, max_station=60.0):
        """y_a..y_b inclusive, intervals <= max_station (spec section 2)."""
        if y_b <= y_a:
            raise ValueError("bad station range %.3f..%.3f" % (y_a, y_b))
        n = max(1, int(math.ceil((y_b - y_a) / max_station)))
        return [y_a + (y_b - y_a) * i / n for i in range(n + 1)]

    def loft(self, y_a, y_b, max_station=60.0):
        """Solid loft between station y_a and y_b, stations every <=60 mm."""
        ys = self.station_list(y_a, y_b, max_station)
        wires = [self.section_wire(y) for y in ys]
        shape = Part.makeLoft(wires, solid=True, ruled=False, closed=False)
        return shape

    def rib(self, y_face, thickness, inward):
        """1.6 mm joint-rib slab at a split face, fused to the part.

        inward=+1 puts the slab on the +y side of the face, -1 on the -y side.
        """
        if inward >= 0:
            return self.loft(y_face, y_face + thickness)
        return self.loft(y_face - thickness, y_face)


# ---------------------------------------------------------------------------
# simple solids
# ---------------------------------------------------------------------------
def cylinder(radius, p0, p1, extra=0.0):
    """Cylinder from p0 to p1 (extra extends at p1)."""
    d = FreeCAD.Vector(p1) - FreeCAD.Vector(p0)
    length = d.Length
    if length <= 1e-9:
        raise ValueError("zero-length cylinder")
    d.normalize()
    return Part.makeCylinder(radius, length + extra,
                             FreeCAD.Vector(p0), d)


def sheared_box(y0, y1, x0, x1, width, z0, z1):
    """Rectangular section (width in x, z0..z1) swept from y0 to y1.

    The section is a rectangle in the x-z plane at y0 and is translated to
    (x1-x0, y1-y0, 0) at y1, so both end faces stay at constant y.
    """
    pts = [FreeCAD.Vector(x0 - width / 2.0, y0, z0),
           FreeCAD.Vector(x0 + width / 2.0, y0, z0),
           FreeCAD.Vector(x0 + width / 2.0, y0, z1),
           FreeCAD.Vector(x0 - width / 2.0, y0, z1),
           FreeCAD.Vector(x0 - width / 2.0, y0, z0)]
    face = Part.Face(Part.makePolygon(pts))
    return face.extrude(FreeCAD.Vector(x1 - x0, y1 - y0, 0.0))


def mirror_shape(shape):
    """Mirror a finished right-hand part across the symmetry plane y=0."""
    return shape.mirror(FreeCAD.Vector(0, 0, 0), FreeCAD.Vector(0, 1, 0))


def planar_prism(origin, u, v, depth, half=900.0):
    """Half-space prism: big rectangle in the plane (origin; u, v), extruded.

    The extrusion direction is u x v, so the caller chooses the side by the
    sign of v.  Used for the elevon hinge/bevel cutting tools.
    """
    u = FreeCAD.Vector(u)
    v = FreeCAD.Vector(v)
    n = u.cross(v)
    if n.Length < 1e-9:
        raise ValueError("planar_prism: u and v are parallel")
    n.normalize()
    o = FreeCAD.Vector(origin)
    pts = [o - u * half - v * half,
           o + u * half - v * half,
           o + u * half + v * half,
           o - u * half + v * half,
           o - u * half - v * half]
    face = Part.Face(Part.makePolygon(pts))
    return face.extrude(n * depth)


# ---------------------------------------------------------------------------
# rod tunnel wall on the real solid
# ---------------------------------------------------------------------------
def rod_wall_sampled(shape, rod_point, y0, y1, r, station=5.0, dz=0.05,
                     span=10.0):
    """Min material between a straight rod tunnel and a part's outer surface.

    Samples vertical lines at the rod position on the actual solid: the lowest
    and highest material z are the outer surfaces (the tunnel is a gap in
    between).  Works with the bevel-cut elevon, so it catches a breakout the
    airfoil-surface formula would miss.  Returns
    (min_wall, y, wall_below, wall_above).
    """
    n = max(1, int(math.ceil((y1 - y0) / station)))
    steps = max(1, int(round(2.0 * span / dz)))
    worst = (1e9, None, None, None)
    for i in range(n + 1):
        y = y0 + (y1 - y0) * i / n
        p = rod_point(y)
        first = last = None
        for k in range(steps + 1):
            zz = p.z - span + dz * k
            if shape.isInside(FreeCAD.Vector(p.x, y, zz), 1e-6, True):
                if first is None:
                    first = zz
                last = zz
        if first is None:
            wall_below = wall_above = -1e9   # no material on the rod line
        else:
            wall_below = (p.z - r) - first
            wall_above = last - (p.z + r)
        w = min(wall_below, wall_above)
        if w < worst[0]:
            worst = (w, y, wall_below, wall_above)
    return worst


# ---------------------------------------------------------------------------
# envelope fit (spec section 7)
# ---------------------------------------------------------------------------
def _convex_hull(points):
    pts = sorted(set((round(p[0], 6), round(p[1], 6)) for p in points))
    if len(pts) <= 2:
        return pts

    def cross(o, a, b):
        return ((a[0] - o[0]) * (b[1] - o[1]) -
                (a[1] - o[1]) * (b[0] - o[0]))

    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def _projected_points(shape, mode, deflection=0.3):
    """2-D footprint points (print-space X,Y) for the given mode.

    Uses the tessellation, not Shape.Vertexes: a loft's Vertexes only hold
    the four trailing-edge end points, not the section contour.
    """
    verts, _facets = shape.tessellate(deflection)
    if mode == "wing":
        pts = [(v.x, v.z) for v in verts]
        height = shape.BoundBox.YLength
    elif mode == "flat":
        pts = [(v.x, v.y) for v in verts]
        height = shape.BoundBox.ZLength
    else:
        raise ValueError("unknown fit mode %r" % mode)
    return pts, height


def fit_print_orientation(shape, envelope_mm, mode="wing", step_deg=5.0):
    """Standing/print orientation search (spec section 7).

    mode "wing": the part stands on its inboard face (the y face closest to
    the symmetry plane), span along +Z; the search rotates about Z in
    ``step_deg`` steps.  mode "flat": the part as modelled (z up) rotated
    about Z.

    Returns dict(angle_deg, bbox_mm, fits, height_mm, mode).
    """
    ex, ey, ez = [float(v) for v in envelope_mm]
    pts, height = _projected_points(shape, mode)
    hull = _convex_hull(pts)
    best = None
    for i in range(int(round(360.0 / step_deg))):
        ang = i * step_deg
        a = math.radians(ang)
        ca, sa = math.cos(a), math.sin(a)
        xs = [p[0] * ca - p[1] * sa for p in hull]
        ys = [p[0] * sa + p[1] * ca for p in hull]
        dx = max(xs) - min(xs)
        dy = max(ys) - min(ys)
        score = max(dx / ex, dy / ey, height / ez)
        key = (score, dx * dy)
        if best is None or key < best[0]:
            best = (key, ang, (dx, dy, height))
    _key, ang, bbox = best
    fits = bbox[0] <= ex + 1e-6 and bbox[1] <= ey + 1e-6 and bbox[2] <= ez + 1e-6
    return {
        "mode": mode,
        "angle_deg": ang,
        "bbox_mm": tuple(round(v, 3) for v in bbox),
        "fits": bool(fits),
        "height_mm": round(height, 3),
    }


# ---------------------------------------------------------------------------
# mass (spec section 8.7)
# ---------------------------------------------------------------------------
def material_key_for(name, params):
    """Map a part name to params.cad.materials (longest matching prefix)."""
    mats = params["cad"]["materials"]
    best = None
    for key in mats:
        if name == key or name.startswith(key + "_"):
            if best is None or len(key) > len(best):
                best = key
    if best is None:
        raise KeyError("no params.cad.materials entry for part %r" % name)
    return best, mats[best]


def print_mass_g(shape, material_key, params):
    """m = A*t_wall_eff*rho + V*infill*rho (spec section 8.7), grams."""
    ps = params["cad"]["print_settings"][material_key]
    area_mm2 = shape.Area
    vol_mm3 = shape.Volume
    return (area_mm2 * float(ps["t_wall_eff_mm"]) * float(ps["rho_gcm3"]) / 1000.0 +
            vol_mm3 * float(ps["infill"]) * float(ps["rho_gcm3"]) / 1000.0)


def solid_mass_g(shape, rho_gcm3):
    """Solid-body mass for reference parts (tubes, rods), grams."""
    return shape.Volume * float(rho_gcm3) / 1000.0


# ---------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------
def expect_valid(shape, name):
    """Assert a usable single-solid part and return it."""
    if shape is None:
        raise AssertionError("%s: empty shape" % name)
    if not shape.isValid():
        raise AssertionError("%s: shape.isValid() is False" % name)
    solids = shape.Solids
    if len(solids) != 1:
        raise AssertionError("%s: expected exactly 1 Solid, got %d" %
                             (name, len(solids)))
    if shape.Volume <= 0.0:
        raise AssertionError("%s: volume %.3f <= 0" % (name, shape.Volume))
    return shape


def common_volume(a, b):
    """Common volume of two shapes (mm^3); 0 for touching-only shapes."""
    try:
        common = a.common(b)
    except Exception:
        return float("nan")
    if common is None or common.isNull():
        return 0.0
    return abs(float(common.Volume))


# ---------------------------------------------------------------------------
# main-spar vertical placement (straight tube through a twisted wing)
# ---------------------------------------------------------------------------
def _local_section_at_spar(wing, y):
    """Airfoil surface z (global) above/below the spar x at station y.

    The section is rotated by the local twist about the quarter chord, so a
    point at chord fraction xc sits at global z = z_airfoil(xc)*c + dz0,
    where dz0 = -(xc-0.25)*c*sin(twist).
    """
    c = wing.chord(y)
    th = math.radians(wing.twist_deg(y))
    xc = 0.25 + (wing.spar_x(y) - wing.quarter_chord(y)) * math.cos(th) / c
    z_up = wing.airfoil.z_upper(xc) * c
    z_lo = wing.airfoil.z_lower(xc) * c
    dz0 = -(xc - 0.25) * c * math.sin(th)
    return xc, z_up + dz0, z_lo + dz0


def choose_spar_z(wing, y0, y1, tunnel_radius, margin=1.2, sample=2.0):
    """Constant z for the straight spar axis that keeps ``margin`` of skin.

    The spar tube is straight (spec section 3) while the section is twisted,
    so the axis cannot follow the local mid-thickness.  Returns the z in the
    middle of the feasible interval plus the interval, or raises if the
    margin cannot be met anywhere.
    """
    lo, hi = -1e9, 1e9
    n = max(1, int(math.ceil((y1 - y0) / sample)))
    for i in range(n + 1):
        y = y0 + (y1 - y0) * i / n
        _xc, z_up, z_lo = _local_section_at_spar(wing, y)
        lo = max(lo, margin + tunnel_radius + z_lo)
        hi = min(hi, z_up - tunnel_radius - margin)
    if lo > hi:
        raise ValueError(
            "spar tunnel cannot keep %.2f mm skin: feasible z interval empty "
            "(%.3f > %.3f) over y=%.1f..%.1f" % (margin, lo, hi, y0, y1))
    return 0.5 * (lo + hi), lo, hi


def spar_clearance_check(wing, z_spar, tunnel_radius, y0, y1, step=20.0):
    """Min modelled material around the spar tunnel at every ``step`` mm."""
    n = max(1, int(math.ceil((y1 - y0) / step)))
    ys = [y0 + (y1 - y0) * i / n for i in range(n + 1)]
    worst = None
    rows = []
    for y in ys:
        _xc, z_up, z_lo = _local_section_at_spar(wing, y)
        below = z_spar - z_lo - tunnel_radius
        above = z_up - z_spar - tunnel_radius
        m = min(below, above)
        rows.append((y, below, above))
        if worst is None or m < worst[0]:
            worst = (m, y, below, above)
    return {"min_mm": worst[0], "y_mm": worst[1],
            "below_mm": worst[2], "above_mm": worst[3],
            "n_stations": len(ys), "step_mm": step, "rows": rows}
