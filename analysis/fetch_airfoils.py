"""
Fetch candidate airfoil coordinates from the AeroSandbox-bundled UIUC database,
write Selig-format .dat files, and build an index of geometric properties.

Run with:  .venv/bin/python analysis/fetch_airfoils.py

Outputs:
    analysis/airfoils/<name>.dat        Selig format: header line = name,
                                       then x y lines, upper surface TE->LE->lower TE.
    analysis/results/airfoils_index.json
"""

import json
import warnings
from pathlib import Path

import numpy as np
import aerosandbox as asb

ROOT = Path(__file__).resolve().parent.parent
AIRFOIL_DIR = ROOT / "analysis" / "airfoils"
RESULTS_DIR = ROOT / "analysis" / "results"

# Candidate names requested for the FW-1 study. "ag..." is a placeholder for the
# AG series and is deliberately not attempted (per task).
REQUESTED_NAMES = [
    "mh45",
    "mh60",
    "mh61",
    "mh62",
    "mh64",
    "s5010",
    "s5020",
    "eh1590",
    "e230",
    "e184",
    "e186",
    "phoenix",
    "clarky",
]
SKIPPED_NAMES = ["ag..."]
# clarky loads and is written, but is flagged as reference-only.
REFERENCE_ONLY = {"clarky"}

# Sampling used for maxima / camber-line checks.
N_SAMPLE = 1001
# Reflex check band, per task definition.
REFLEX_X_MIN = 0.85
REFLEX_X_MAX = 1.0
N_REFLEX = 301


def reflex_metrics(airfoil: "asb.Airfoil") -> dict:
    """
    Geometric reflex test on the camber line z/c(x/c) in [0.85, 1.0].

    The task defines reflex as: camber line z/c below its own value at x/c=0.85,
    trending upward towards the TE (slope > 0). Taken literally, "slope > 0 over
    the whole band" and "below the value at 0.85 somewhere in the band" cannot
    both hold across the full band, so this implements the combined shape that
    the definition describes:
        dip    : min(camber in [0.85, 1]) < camber(0.85)   (camber line dips)
        upward : camber-line slope > 0 at the trailing edge (turned-up TE)
        reflex = dip and upward
    The raw numbers are stored alongside so the decision can be re-checked.
    """
    x = np.linspace(REFLEX_X_MIN, REFLEX_X_MAX, N_REFLEX)
    camber = airfoil.local_camber(x)
    camber_085 = float(airfoil.local_camber(REFLEX_X_MIN))
    slope = np.gradient(camber, x)

    i_min = int(np.argmin(camber))
    te_slope = float(slope[-1])
    dip = bool(camber[i_min] < camber_085)
    upward = bool(te_slope > 0)

    return {
        "reflex": dip and upward,
        "camber_at_x_over_c_0.85": camber_085,
        "min_camber_in_band": float(camber[i_min]),
        "min_camber_x_over_c": float(x[i_min]),
        "TE_camber_y_over_c": float(camber[-1]),
        "TE_camber_slope": te_slope,
        "camber_slope_positive_across_band": bool(np.all(slope > 0)),
        "dip_below_camber_at_0.85": dip,
        "upward_at_TE": upward,
    }


def analyze(name: str) -> dict:
    """Load one airfoil, write its .dat, return its index entry."""
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        airfoil = asb.Airfoil(name)
    warnings_raised = [str(w.message) for w in caught_warnings]

    coords = airfoil.coordinates
    if coords is None:
        raise ValueError(f"Airfoil '{name}' loaded without coordinates (ASB warning: {warnings_raised})")
    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 2 or coords.shape[1] != 2 or coords.shape[0] < 3:
        raise ValueError(f"Airfoil '{name}' has unusable coordinates, shape={coords.shape}")
    if not np.all(np.isfinite(coords)):
        raise ValueError(f"Airfoil '{name}' has non-finite coordinates")

    # Write Selig .dat exactly as AeroSandbox stores the coordinates.
    dat_path = AIRFOIL_DIR / f"{name}.dat"
    contents = airfoil.write_dat(include_name=True)
    dat_path.write_text(contents + "\n")

    x = np.linspace(0.0, 1.0, N_SAMPLE)
    thickness = airfoil.local_thickness(x)
    camber = airfoil.local_camber(x)

    max_thickness = float(airfoil.max_thickness(x_over_c_sample=x))
    max_camber = float(airfoil.max_camber(x_over_c_sample=x))
    max_thickness_x = float(x[int(np.argmax(thickness))])
    max_camber_x = float(x[int(np.argmax(camber))])
    # Signed max is not informative for airfoils whose mean line lies below the
    # chord (e.g. e230), so also record the largest absolute camber.
    max_abs_camber = float(np.max(np.abs(camber)))
    max_abs_camber_x = float(x[int(np.argmax(np.abs(camber)))])

    entry = {
        "name": name,
        "n_points": int(coords.shape[0]),
        "max_thickness_t_over_c": max_thickness,
        "max_thickness_x_over_c": max_thickness_x,
        "max_camber_y_over_c": max_camber,
        "max_camber_x_over_c": max_camber_x,
        "max_abs_camber_y_over_c": max_abs_camber,
        "max_abs_camber_x_over_c": max_abs_camber_x,
        "TE_thickness_t_over_c": float(airfoil.TE_thickness()),
        "LE_radius_over_c": float(airfoil.LE_radius()),
        "dat_file": str(dat_path.relative_to(ROOT)),
        "reference_only": name in REFERENCE_ONLY,
    }
    entry.update(reflex_metrics(airfoil))
    if warnings_raised:
        entry["asb_warnings"] = warnings_raised
    return entry


def main() -> None:
    AIRFOIL_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    entries = []
    missing = []

    for name in REQUESTED_NAMES:
        try:
            entry = analyze(name)
            entries.append(entry)
            print(
                f"OK      {name:<8} n={entry['n_points']:>3}  "
                f"t/c={entry['max_thickness_t_over_c']:.4f} @ {entry['max_thickness_x_over_c']:.3f}  "
                f"camber={entry['max_camber_y_over_c']:.4f} @ {entry['max_camber_x_over_c']:.3f}  "
                f"TEt={entry['TE_thickness_t_over_c']:.4f}  reflex={entry['reflex']}"
            )
        except Exception as e:  # noqa: BLE001 - report, never fabricate
            missing.append({"name": name, "reason": f"{type(e).__name__}: {e}"})
            print(f"MISSING {name:<8} {type(e).__name__}: {e}")

    index = {
        "source": f"AeroSandbox {asb.__version__} bundled UIUC airfoil database",
        "n_airfoils": len(entries),
        "missing": missing,
        "skipped": SKIPPED_NAMES,
        "airfoils": entries,
    }
    out_path = RESULTS_DIR / "airfoils_index.json"
    with open(out_path, "w") as f:
        json.dump(index, f, indent=2)

    print(f"\nWrote {out_path}")
    print(f"Wrote {len(entries)} .dat files to {AIRFOIL_DIR}")
    print(f"Missing: {[m['name'] for m in missing] if missing else 'none'}")


if __name__ == "__main__":
    main()
