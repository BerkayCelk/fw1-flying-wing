# FW-1: 3D-printable flying wing

[![FW-1: CAD model, exploded view and simulated flight](docs/video/fw1.webp)](docs/video/fw1.mp4)

*CAD model, exploded view and a JSBSim flight, 27 s, no sound. Click for the
[full video](docs/video/fw1.mp4).*

A 1.4 m swept flying wing with a single pusher motor, designed from scratch:
sizing, airfoil, stability, a parametric FreeCAD model you can 3D print, and a
flight model that runs in JSBSim and FlightGear.

I'm a mechanical engineering student, and I wanted one project where I could
follow the whole chain myself: pick a target speed, choose an airfoil, find a
trim point, prove the static margin, build the CAD, and check the result in a
flight simulator before printing anything.

A flying wing is a good test case: one wing, two elevons, no tail, so every
decision shows up in the CG and the trim. The mission is a hand-launch,
belly-landing wing for line-of-sight and light FPV flying, printed in 23 parts
on a desktop printer.

An earlier design (FW-V4) had an audit that found four mirroring errors and a
hinge that collided with the wing. FW-1 starts from clean geometry, and those
lessons are now checks in [`cad/fw1_validate.py`](cad/fw1_validate.py).

Another goal was to build a technical project that would be hard for one
person to do alone, putting my AI skills on top of my own knowledge.

I think a mechanical engineer has to adapt to the age and the future, and for
me that means developing AI skills as part of the job. This project is where I
try both at the same time.

The repo has about 14,500 lines of Python for the sizing sweeps, XFOIL runs,
CAD and flight model, in a long loop of small experiments. I used Claude Code
as a coding assistant to write and run those scripts faster than I could
alone; the targets and the limits are mine.

**Status: designed and simulated, not built yet.** I have not printed or flown
it, so every number below comes from a script in this repo, not from a
measurement.

## Numbers

| | |
|---|---|
| Span / wing area / aspect ratio | 1400 mm / 0.26 m² / 7.5 |
| Leading-edge sweep / washout | 26° / 8° |
| Airfoil | S5010, picked from 12 candidates |
| Mass from the CAD mass model | 902 g (design limit 1.0 kg) |
| Static margin | 7.1 % nominal, 5.1–9.1 % by moving the battery |
| Cruise / stall speed | 13 m/s / 10.8 m/s at 1.0 kg |
| Controls | 2 elevons, 2 fixed tip fins |
| Power | 980 KV motor, 9×6 propeller, 3S 2200 mAh |
| Printed parts | 23, all inside 240 × 240 × 240 mm |

![FW-1 rendered from the CAD model](docs/hero.png)

## Bill of materials

| Item | Model | Qty | Mass |
|---|---|---|---|
| Motor | SunnySky X2212 V3 980KV | 1 | 57 g |
| ESC | Hobbywing Skywalker 30A V2 | 1 | 33 g |
| Servos | EMAX ES08MA II | 2 | 24 g |
| Flight controller | Matek F405-WTE | 1 | 22 g |
| GPS | Matek M10Q-5883 | 1 | 8 g |
| FPV camera | Caddx Ratel 2 | 1 | 5.9 g |
| Battery | Gens ace 3S 2200 mAh 25C | 1 | 172 g |

The table adds up to 322 g. Printed parts: 23 (20 LW-PLA, 3 PETG), 433 g.
Carbon tube and pins: 57 g (Ø8×6 spar, Ø4 and Ø2/Ø3 pins). The last 90 g is
allowance: wiring, connectors, glue, the VTX + antenna (10 g, model not chosen
yet) and the propeller (20 g). Total: 902 g.

Full list with cut lengths and print notes: [`docs/BOM.md`](docs/BOM.md)
(Turkish). Print orientation and fit per part:
[`export/PRINT_TABLE.md`](export/PRINT_TABLE.md).

## How it was designed

1. **Sizing.** Compared 180 planforms on stall speed, endurance, Reynolds number
   and printer limits.
2. **Airfoil.** XFOIL polars at four Reynolds numbers, cross-checked with
   NeuralFoil.
3. **Trim and stability.** Vortex-lattice and lifting-line studies in
   AeroSandbox. My first iteration did not trim with neutral elevons, so I
   rejected it; more washout fixed it.
4. **CAD.** Python scripts build the FreeCAD model from
   [`params.yaml`](params.yaml), the single source of truth. A validation
   script checks interference, left/right symmetry, elevon travel, wall
   thickness, print size and centre of gravity.
5. **Flight dynamics.** AVL derivatives and CAD mass properties go into JSBSim,
   then I compare the JSBSim modes with AVL's own.

The CAD check caught a real error: the early CG estimate was too far aft, and
the mass model gave a 13 % static margin instead of 6 %. I redesigned the
battery bay and the pod to recover it. Every decision, including the rejected
ones, is in [`docs/DECISIONS.md`](docs/DECISIONS.md).

## Simulation at 13 m/s

| | AVL | JSBSim |
|---|---|---|
| Trim angle of attack | 5.76° | 5.71° |
| Trim elevon (trailing edge down) | 3.03° | 3.01° |
| Short period, natural frequency | 12.4 rad/s | 14.0 rad/s |
| Dutch roll, natural frequency | 5.25 rad/s | 5.21 rad/s |
| Spiral, time to double | 13.0 s | 12.9 s |

![Pitch response to an elevator doublet in JSBSim](sim/results/pitch_doublet.png)

AVL first reported a stable spiral while JSBSim showed a divergent one. The
cause was AVL's default zero pitch attitude in the mode analysis; set it to the
trim angle of attack and the two agree. Full comparison in
[`sim/results/jsbsim_validation.md`](sim/results/jsbsim_validation.md).

## What I still do not trust

- Thrust, current and endurance are estimates. I could not find a thrust table
  for this motor, so it needs a bench test before flight.
- The spiral mode is unstable and the phugoid is lightly damped. I am relying
  on a stabilised flight-controller mode for now; 2–3° of dihedral is my
  candidate fix.
- A hand launch with fixed controls does not work in simulation: the aircraft
  pitches up and tumbles. It needs elevon trim and active control.
- The solvers disagree on some values. Lifting-line gives a cruise L/D of 11.8
  and near-zero elevon; JSBSim, with a windmilling propeller and extra drag,
  gives 7.9 and 3° of elevon.
- Behaviour past the stall is assumed, and the structure is a hand calculation,
  no FEA.

## Running it

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python sim/validate_jsbsim.py        # trim, modes, doublets, launch, glide
./sim/fly.sh                                   # fly it in FlightGear 2024.1 (Flatpak)
```

XFOIL, AVL and FreeCAD are only needed for the other steps, see
[`tools/README.md`](tools/README.md).

```sh
.venv/bin/python analysis/avl_run.py           # stability derivatives and modes
tools/freecadcmd cad/fw1_build.py              # rebuild the CAD model
tools/freecadcmd cad/fw1_validate.py           # full CAD check, takes over 10 minutes
```

## What is where

| Path | Contents |
|---|---|
| `params.yaml` | Design parameters used by the analysis and CAD scripts |
| `analysis/` | Sizing, airfoil, stability and propulsion studies, with results |
| `cad/` | FreeCAD generators, validation script and `FW1.FCStd` |
| `export/` | STEP and STL files, and the print table |
| `sim/` | JSBSim model, FlightGear aircraft and validation results |
| `docs/` | Decision log, CAD specification, validation, report, parts list, assembly guide |

The report, parts list, assembly guide and FlightGear guide are in Turkish.

## License

[MIT](LICENSE). Airfoil coordinates come from the UIUC database bundled with
AeroSandbox.
