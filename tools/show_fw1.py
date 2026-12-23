# Opens FW1.FCStd in the FreeCAD GUI with family colours and an isometric view.
# Usage: FreeCAD_1.1.4.AppImage tools/show_fw1.py
import os
import FreeCAD as App
import FreeCADGui as Gui

doc = App.openDocument(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "cad", "FW1.FCStd"))
App.setActiveDocument(doc.Name)
Gui.ActiveDocument = Gui.getDocument(doc.Name)

colours = [
    ("WING", (0.80, 0.80, 0.84)), ("CENTER", (0.62, 0.79, 0.95)),
    ("ELEVON", (0.95, 0.55, 0.15)), ("FIN", (0.15, 0.25, 0.55)),
    ("POD", (0.35, 0.70, 0.35)), ("HATCH", (0.20, 0.50, 0.25)),
    ("SPAR_JOINER", (0.15, 0.15, 0.15)), ("MOTOR_", (0.15, 0.15, 0.15)),
    ("SPAR_TUBE", (0.05, 0.05, 0.05)), ("BATTERY", (0.85, 0.20, 0.20)),
    ("ESC", (0.85, 0.20, 0.20)), ("FC", (0.85, 0.20, 0.20)), ("GPS", (0.85, 0.20, 0.20)),
    ("CAMERA", (0.85, 0.20, 0.20)), ("SERVO", (0.85, 0.20, 0.20)), ("MOTOR", (0.55, 0.55, 0.55)),
]
for o in doc.Objects:
    vo = getattr(o, "ViewObject", None)
    if vo is None or not hasattr(o, "Shape"):
        continue
    for prefix, c in colours:
        if o.Name.startswith(prefix):
            try:
                vo.ShapeColor = c
            except Exception:
                pass
            break
    if o.Name == "PROP_DISC":
        vo.Transparency = 80

view = Gui.ActiveDocument.ActiveView
view.viewIsometric()
view.fitAll()
