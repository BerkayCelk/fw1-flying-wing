"""Tessellate every CAD part in its assembled position for make_video.py.

Run:  tools/freecadcmd docs/video/export_parts.py
"""
import os

import FreeCAD
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TOLERANCE_MM = 0.4

doc = FreeCAD.openDocument(os.path.join(ROOT, "cad", "FW1.FCStd"))
arrays = {}
for obj in doc.Objects:
    if obj.TypeId != "Part::Feature" or obj.Name == "PROP_DISC":
        continue
    vertices, facets = obj.Shape.tessellate(TOLERANCE_MM)
    arrays[obj.Name + ".v"] = np.array([[p.x, p.y, p.z] for p in vertices], dtype=np.float32) / 1000.0
    arrays[obj.Name + ".f"] = np.array(facets, dtype=np.int32)
os.makedirs(os.path.join(HERE, "build"), exist_ok=True)
np.savez_compressed(os.path.join(HERE, "build", "parts.npz"), **arrays)
print("exported %d parts: %s" % (len(arrays) // 2, " ".join(sorted(k[:-2] for k in arrays if k.endswith(".v")))))
