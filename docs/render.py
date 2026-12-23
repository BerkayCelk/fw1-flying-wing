# FW-1 render script -- run headless with:
#   tools/freecadcmd docs/render.py
#
# Opens cad/FW1.FCStd (read-only), tessellates every printed part and the REF
# electronics, and writes four matplotlib images into docs/:
#   render_top.png     top view (x down/aft)
#   render_side.png    side view from starboard (+y)
#   render_iso.png     3D isometric, flat-shaded
#   render_bottom.png  bottom view (pod + hatches)
#
# FreeCAD 1.1.4 ships matplotlib 3.10, so everything runs in one process.
# Body axes: x aft, y right (starboard), z up; origin = root LE at symmetry
# plane; all units mm.

import os
import sys

import numpy as np

import FreeCAD
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC_PATH = os.path.join(ROOT, "cad", "FW1.FCStd")
OUT_DIR = os.path.join(ROOT, "docs")
TESSELLATION_MM = 0.5

# ---------------------------------------------------------------- colours ---
# family -> (colour, alpha)
FAMILIES = {
    "wing":       ("#b9bcc0", 1.0),   # grey
    "centre":     ("#9ecbe8", 1.0),   # light blue
    "elevon":     ("#e8892b", 1.0),   # orange
    "fin":        ("#1f3864", 1.0),   # navy
    "pod":        ("#4c9a52", 1.0),   # green
    "hatch":      ("#2b5e30", 1.0),   # dark green
    "structure":  ("#2a2a2a", 1.0),   # black (joiner, motor mount/plate)
    "electronics": ("#c62f2f", 1.0),  # red
    "prop":       ("#8a8a8a", 0.18),  # transparent prop disc
}

FAMILY_LABEL = {
    "wing": "WING (kanat panelleri)",
    "centre": "CENTER (orta bölüm)",
    "elevon": "ELEVON",
    "fin": "FIN (kanatçık)",
    "pod": "POD (gövde)",
    "hatch": "HATCH (kapaklar)",
    "structure": "JOINER / MOUNT (PETG)",
    "electronics": "Elektronik (REF)",
    "prop": "Pervane diski",
}


def family_of(name):
    """Part name -> colour family; None = not rendered (carbon, screws)."""
    if name.startswith("WING_"):
        return "wing"
    if name.startswith("CENTER_"):
        return "centre"
    if name.startswith("ELEVON_"):
        return "elevon"
    if name.startswith("FIN_"):
        return "fin"
    if name.startswith("POD_"):
        return "pod"
    if name.startswith("HATCH_"):
        return "hatch"
    if name in ("SPAR_JOINER", "MOTOR_MOUNT", "MOTOR_PLATE"):
        return "structure"
    if name in ("BATTERY", "ESC", "FC", "GPS", "CAMERA", "MOTOR",
                "SERVO_L", "SERVO_R"):
        return "electronics"
    if name == "PROP_DISC":
        return "prop"
    return None


# ------------------------------------------------------------------ load ----
def load_parts():
    doc = FreeCAD.openDocument(DOC_PATH)
    parts = []
    for obj in doc.Objects:
        if obj.TypeId != "Part::Feature":
            continue
        fam = family_of(obj.Name)
        if fam is None:
            continue
        vertices, facets = obj.Shape.tessellate(TESSELLATION_MM)
        if not facets:
            print("WARNING: no facets for %s" % obj.Name)
            continue
        v = np.array([[p.x, p.y, p.z] for p in vertices], dtype=float)
        f = np.array(facets, dtype=int)
        parts.append({"name": obj.Name, "family": fam, "v": v, "f": f})
        print("  tessellated %-14s %7d facets" % (obj.Name, len(f)))
    print("parts loaded: %d, triangles: %d"
          % (len(parts), sum(len(p["f"]) for p in parts)))
    return parts


# ------------------------------------------------------------- 2D views ----
def draw_flat_view(parts, view, title, path, mirror_y=False):
    """Orthographic 2D view built from the tessellated triangles.

    view 'top'    : looking down (-z), x increases downwards on the page
    view 'bottom' : looking up (+z), x downwards, y mirrored (as seen from below)
    view 'side'   : looking from starboard (+y) towards -y, x to the right, z up
    """
    polys, colors, keys, prio = [], [], [], []
    for p in parts:
        tri = p["v"][p["f"]]
        if view in ("top", "bottom"):
            xy = tri[:, :, [1, 0]].copy()
            if mirror_y:
                xy[:, :, 0] = -xy[:, :, 0]
            depth = tri[:, :, 2].mean(axis=1)
            key = depth if view == "top" else -depth
        else:
            xy = tri[:, :, [0, 2]]
            key = tri[:, :, 1].mean(axis=1)
        col, alpha = FAMILIES[p["family"]]
        n = len(tri)
        polys.extend(xy)
        colors.extend([(col, alpha)] * n)
        keys.append(key)
        # the hatches are the outermost lower surface: force them last in the
        # bottom view so the 0.2 mm flush fit does not z-fight with the pod
        prio.append(np.full(n, 1 if (view == "bottom" and p["family"] == "hatch")
                            else 0))
    keys = np.concatenate(keys)
    prio = np.concatenate(prio)
    order = np.lexsort((keys, prio))
    polys = [polys[i] for i in order]
    colors = [colors[i] for i in order]

    fig, ax = plt.subplots(figsize=(11.5, 8.0), dpi=150)
    ax.add_collection(PolyCollection(polys, facecolors=colors,
                                     edgecolors="none", antialiased=False))
    ax.autoscale_view()
    ax.set_aspect("equal")
    if view in ("top", "bottom"):
        ax.invert_yaxis()
        ax.set_xlabel("y [mm]  (+ sağ / starboard)")
        ax.set_ylabel("x [mm]  (aşağı = kıç / aft)")
    else:
        ax.set_xlabel("x [mm]  (kıç / aft)")
        ax.set_ylabel("z [mm]")

    fams = [f for f in FAMILIES if any(p["family"] == f for p in parts)]
    handles = [Patch(facecolor=FAMILIES[f][0], alpha=min(1.0, FAMILIES[f][1] + 0.15),
                     label=FAMILY_LABEL[f]) for f in fams]
    ax.legend(handles=handles, loc="upper right", fontsize=7, framealpha=0.9)
    ax.set_title(title)
    ax.grid(True, color="#dddddd", linewidth=0.4)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


# -------------------------------------------------------------- 3D view ----
def draw_iso_view(parts, title, path):
    light = np.array([0.35, -0.65, 0.90])
    light = light / np.linalg.norm(light)
    solid_polys, solid_colors = [], []
    prop_polys, prop_colors = [], []
    for p in parts:
        tri = p["v"][p["f"]]
        n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        ln = np.linalg.norm(n, axis=1)
        ln[ln == 0] = 1.0
        n = n / ln[:, None]
        shade = 0.40 + 0.60 * np.abs(n @ light)
        base = np.array(matplotlib.colors.to_rgb(FAMILIES[p["family"]][0]))
        rgba = np.clip(base[None, :] * shade[:, None], 0.0, 1.0)
        if p["family"] == "prop":
            prop_polys.extend(tri)
            prop_colors.extend([tuple(rgba[i]) + (FAMILIES["prop"][1],)
                                for i in range(len(tri))])
        else:
            solid_polys.extend(tri)
            solid_colors.extend([tuple(c) + (1.0,) for c in rgba])

    fig = plt.figure(figsize=(11.0, 8.5), dpi=150)
    ax = fig.add_subplot(111, projection="3d")
    ax.add_collection3d(Poly3DCollection(solid_polys, facecolors=solid_colors,
                                         edgecolors="none", linewidths=0,
                                         antialiased=False))
    if prop_polys:
        ax.add_collection3d(Poly3DCollection(prop_polys, facecolors=prop_colors,
                                             edgecolors="none", linewidths=0,
                                             antialiased=False))
    allv = np.concatenate([p["v"] for p in parts])
    lo, hi = allv.min(axis=0), allv.max(axis=0)
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_zlim(lo[2], hi[2])
    ax.set_box_aspect(tuple(hi - lo), zoom=1.30)
    ax.set_proj_type("ortho")
    ax.view_init(elev=30, azim=-138)
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    ax.set_zlabel("z [mm]")
    ax.set_title(title)
    ax.grid(False)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_visible(False)
        axis.pane.set_edgecolor((1.0, 1.0, 1.0, 1.0))
    fams = [f for f in FAMILIES if f != "prop" and any(p["family"] == f for p in parts)]
    handles = [Patch(facecolor=FAMILIES[f][0], label=FAMILY_LABEL[f]) for f in fams]
    ax.legend(handles=handles, loc="upper left", fontsize=7, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


# ------------------------------------------------------------------ main ---
def main():
    parts = load_parts()
    outputs = [
        draw_flat_view(parts, "top", "FW-1 — üst görünüm (x aşağı/arkaya)",
                       os.path.join(OUT_DIR, "render_top.png")),
        draw_flat_view(parts, "side", "FW-1 — yan görünüm (+y'den bakış)",
                       os.path.join(OUT_DIR, "render_side.png")),
        draw_iso_view(parts, "FW-1 — izometrik görünüm",
                      os.path.join(OUT_DIR, "render_iso.png")),
        draw_flat_view(parts, "bottom",
                       "FW-1 — alt görünüm (pod ve kapaklar; y aynalanmış)",
                       os.path.join(OUT_DIR, "render_bottom.png"), mirror_y=True),
    ]
    for path in outputs:
        size = os.path.getsize(path) if os.path.exists(path) else 0
        print("WROTE %-40s %8d bytes" % (path, size))
    print("done")


# freecadcmd executes the file as a module named after the file stem (not
# "__main__"), so main() is called directly instead of behind a __main__ guard.
main()
