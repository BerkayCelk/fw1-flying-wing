# External tools

These are not in the repository; install them yourself. Everything under
`analysis/results/` is committed, so you only need them to re-run the studies.

| Tool | Version used | Expected at | Needed for |
|---|---|---|---|
| [XFOIL](https://web.mit.edu/drela/Public/web/xfoil/) | 6.99 | `tools/xfoil` | `analysis/airfoil_study.py` |
| [AVL](https://web.mit.edu/drela/Public/web/avl/) | 3.40b | `tools/avl/avl` | `analysis/avl_run.py` |
| [FreeCAD](https://www.freecad.org/) | 1.1.4 | `FREECAD=/path/to/FreeCAD.AppImage`, or `freecadcmd` on `PATH` | everything run through `tools/freecadcmd` |
| [FlightGear](https://www.flightgear.org/) | 2024.1 (Flatpak) | `org.flightgear.FlightGear` | `sim/fly.sh` |

AVL was built from source with gfortran. On a current compiler, the bundled
Makefile needed `GFIX = -fallow-argument-mismatch`.
