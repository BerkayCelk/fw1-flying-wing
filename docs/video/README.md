# Project video

`fw1.mp4` is the full video; `fw1.webp` is the smaller copy shown in the main README.
The aircraft is the CAD model. In the flight scene its position, attitude, elevons
and the on-screen numbers come from a JSBSim run logged by `fly.py`. The ground is
only a visual reference with a 10 m grid.

To rebuild it from the repository root (needs FreeCAD, `uv`, `ffmpeg` and `xvfb-run`):

```sh
tools/freecadcmd docs/video/export_parts.py
.venv/bin/python docs/video/fly.py
for k in 0 1 2; do
  xvfb-run -a uv run --no-project --with pyvista --with pillow \
    python docs/video/render.py shard $k 3 &
done; wait
uv run --no-project --with pyvista --with pillow python docs/video/render.py encode
```
