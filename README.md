# FW-1: 3D-printable flying wing

A 1.4 m swept flying wing with a single pusher motor, taken from requirements
through airfoil selection, stability analysis and parametric CAD to a flight
model that runs in JSBSim and FlightGear.

**Status:** design and simulation complete. The aircraft has not been printed or
flown, and every performance figure below is computed, not measured.

[![FW-1: CAD model, exploded view and simulated flight](docs/video/fw1.webp)](docs/video/fw1.mp4)

*CAD model, exploded view and a flight computed in JSBSim. Click for the
[full-quality video](docs/video/fw1.mp4).*

## Design summary

| | |
|---|---|
| Span / wing area / aspect ratio | 1400 mm / 0.26 m² / 7.5 |
| Leading-edge sweep / washout | 26° / 8° |
| Airfoil | S5010, chosen from 12 candidates |
| Mass, from the CAD mass model | 902 g (design limit 1.0 kg) |
| Static margin | 7.1 % nominal, 5.1–9.1 % by sliding the battery |
| Cruise / stall speed | 13 m/s / 10.8 m/s at 1.0 kg |
| Controls | 2 elevons, 2 fixed tip fins |
| Power | 980 KV motor, 9×6 propeller, 3S 2200 mAh |
| Printed parts | 23, each within 240 × 240 × 240 mm |

![FW-1 rendered from the CAD model](docs/hero.png)

## How it was designed

1. **Sizing.** A sweep of 180 planforms against stall speed, endurance, Reynolds
   number and printer limits.
2. **Airfoil.** XFOIL polars at four Reynolds numbers, cross-checked with
   NeuralFoil.
3. **Trim and stability.** Vortex-lattice and lifting-line studies in
   AeroSandbox. The first iteration was rejected because no configuration
   trimmed with neutral elevons; more washout fixed it.
4. **CAD.** Python scripts generate the FreeCAD model from
   [`params.yaml`](params.yaml). A validation script checks interference,
   left/right symmetry, elevon travel, wall thickness, print size and centre of
   gravity.
5. **Flight dynamics.** AVL derivatives and CAD mass properties feed a JSBSim
   model, which is then compared with AVL's own modes.

The CAD check caught a real error: the early estimate put the centre of gravity
too far aft, and the integrated model showed a 13 % static margin instead of 6 %.
The battery bay and pod were redesigned to recover it. Every decision, including
the rejected ones, is in [`docs/DECISIONS.md`](docs/DECISIONS.md).

## Simulation results

Level flight at 13 m/s:

| | AVL | JSBSim |
|---|---|---|
| Trim angle of attack | 5.76° | 5.71° |
| Trim elevon (trailing edge down) | 3.03° | 3.01° |
| Short period, natural frequency | 12.4 rad/s | 14.0 rad/s |
| Dutch roll, natural frequency | 5.25 rad/s | 5.21 rad/s |
| Spiral, time to double | 13.0 s | 12.9 s |

![Pitch response to an elevator doublet in JSBSim](sim/results/pitch_doublet.png)

AVL first reported a stable spiral while JSBSim showed a divergent one. The cause
was AVL's default pitch attitude of zero in its mode analysis; with the attitude
set to the trim angle of attack, the two agree. The full comparison is in
[`sim/results/jsbsim_validation.md`](sim/results/jsbsim_validation.md).

## Known limitations

- Thrust, current and endurance are estimates. No manufacturer thrust table was
  found for this motor, so a bench test is needed before flight.
- The spiral mode is unstable and the phugoid is lightly damped. The design relies
  on a stabilised flight-controller mode; 2–3° of dihedral is the candidate fix.
- A hand launch with fixed controls does not work in simulation: the aircraft
  pitches up and tumbles. It needs elevon trim and active control.
- The solvers disagree on some values. Lifting-line gives a cruise L/D of 11.8 and
  near-zero elevon; the JSBSim glide, which includes a windmilling propeller and
  extra drag, gives 7.9 and 3° of elevon.
- Behaviour beyond the stall is assumed, and structural strength is a hand
  calculation without FEA.

## Running it

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python sim/validate_jsbsim.py        # trim, modes, doublets, launch, glide
./sim/fly.sh                                   # fly it in FlightGear 2024.1 (Flatpak)
```

The other steps need XFOIL, AVL or FreeCAD; see [`tools/README.md`](tools/README.md).

```sh
.venv/bin/python analysis/avl_run.py           # stability derivatives and modes
tools/freecadcmd cad/fw1_build.py              # rebuild the CAD model
tools/freecadcmd cad/fw1_validate.py           # full CAD check, takes over 10 minutes
```

## Repository layout

| Path | Contents |
|---|---|
| `params.yaml` | Design parameters used by the analysis and CAD scripts |
| `analysis/` | Sizing, airfoil, stability and propulsion studies, with results |
| `cad/` | FreeCAD generators, validation script and `FW1.FCStd` |
| `export/` | STEP and STL files, and the print table |
| `sim/` | JSBSim model, FlightGear aircraft and validation results |
| `docs/` | Decision log, CAD specification, CAD validation, report, parts list, assembly guide |

The report, parts list, assembly guide and FlightGear guide are in Turkish.

## Use of AI

This project was built with heavy AI assistance. I set the goal and constraints;
Claude proposed most of the engineering decisions, wrote the analysis and CAD
scripts, and coordinated smaller models for routine work.

## License

[MIT](LICENSE). Airfoil coordinates come from the UIUC database bundled with
AeroSandbox.
