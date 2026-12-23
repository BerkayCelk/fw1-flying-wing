"""
XFOIL smoke test for the FW-1 analysis pipeline.

Runs the bundled XFOIL 6.99 binary on mh45 through stdin:
    Re = 200,000, Ncrit = 9, alpha = 0..8 deg step 2, viscous.

Graphical plotting is disabled with PLOP -> G F. The polar is written by
XFOIL itself (PACC) to analysis/results/xfoil_smoke_mh45.txt.

Run with:  .venv/bin/python analysis/xfoil_smoke.py
"""

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
XFOIL = ROOT / "tools" / "xfoil"
AIRFOIL = ROOT / "analysis" / "airfoils" / "mh45.dat"
POLAR = ROOT / "analysis" / "results" / "xfoil_smoke_mh45.txt"

RE = 200_000
NCRIT = 9
ALPHA_START = 0.0
ALPHA_END = 8.0
ALPHA_STEP = 2.0
TIMEOUT_S = 60

# XFOIL reads these commands from stdin in order.
#   LOAD    : read the Selig .dat
#   PLOP/G F: enter plot-options menu and turn graphics off
#   OPER    : operating-point menu
#   VISC    : viscous mode at the given Reynolds number
#   N       : critical amplification factor (Ncrit)
#   PACC    : start polar accumulation; filename line, then blank = no dump file
#   ASEQ    : alpha sequence start, end, step
#   <blank> : leave OPER menu
#   QUIT    :.exit XFOIL
COMMANDS = (
    f"LOAD {AIRFOIL.relative_to(ROOT)}\n"
    "PLOP\n"
    "G F\n"
    "\n"
    "OPER\n"
    f"VISC {RE}\n"
    f"N {NCRIT}\n"
    "PACC\n"
    f"{POLAR.relative_to(ROOT)}\n"
    "\n"
    f"ASEQ {ALPHA_START} {ALPHA_END} {ALPHA_STEP}\n"
    "\n"
    "QUIT\n"
)


def main() -> None:
    if not XFOIL.exists():
        raise FileNotFoundError(f"XFOIL binary not found: {XFOIL}")
    if not AIRFOIL.exists():
        raise FileNotFoundError(
            f"Airfoil file not found: {AIRFOIL}\n"
            "Run .venv/bin/python analysis/fetch_airfoils.py first."
        )
    POLAR.parent.mkdir(parents=True, exist_ok=True)
    if POLAR.exists():
        POLAR.unlink()

    print(f"Running: {XFOIL}  (Re={RE}, Ncrit={NCRIT}, alpha {ALPHA_START}..{ALPHA_END} step {ALPHA_STEP})")
    try:
        result = subprocess.run(
            [str(XFOIL)],
            input=COMMANDS,
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=TIMEOUT_S,
        )
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"XFOIL did not finish within {TIMEOUT_S} s")

    if not POLAR.exists():
        tail = "\n".join(result.stdout.splitlines()[-30:])
        raise RuntimeError(
            f"XFOIL did not produce {POLAR} (return code {result.returncode}).\n"
            f"Last stdout lines:\n{tail}\nstderr:\n{result.stderr[-2000:]}"
        )

    text = POLAR.read_text()
    data_rows = [line for line in text.splitlines() if line.strip() and line.strip()[0].isdigit()]
    if not data_rows:
        raise RuntimeError(f"Polar file {POLAR} contains no data rows:\n{text}")

    print(f"\nXFOIL return code: {result.returncode}")
    print(f"Polar written to: {POLAR}")
    print("\nPolar file contents:\n")
    print(text)


if __name__ == "__main__":
    main()
