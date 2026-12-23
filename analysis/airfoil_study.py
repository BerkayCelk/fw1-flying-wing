"""
2D airfoil trade study for the FW-1 flying wing (XFOIL + NeuralFoil cross-check).

For every airfoil and Reynolds number:
  - load the Selig .dat in XFOIL, repanel (PANE, 160 nodes),
  - OPER / VISC <Re> / ITER 200 / VPAR N 9 (Ncrit = 9), Mach 0,
  - sweep alpha 0 -> +16 deg step 0.5 (PACC file A),
  - INIT, then sweep alpha 0 -> -6 deg step 0.5 (PACC file B),
  - merge the two polars, sort by alpha, drop duplicate alphas.

Alphas that appear in a sweep but are absent from its polar file are treated as
non-converged and recorded. Interpolated metrics are only computed when the
bracketing points are at most 1.0 deg apart in alpha; otherwise the metric is
null.

Cross-check: XFOIL vs NeuralFoil (model_size="large") at alpha = 0, 4, 8 deg.

Outputs (analysis/results/):
  airfoil_study.json              all metrics, non-converged lists, NF cross-check
  airfoil_polars/<name>_Re<re>.csv merged polar
  airfoil_summary.md              per-Re summary tables, flags, non-convergence
  airfoil_polars.png              cl-alpha, cl-cd, cm-alpha, cl/cd-alpha at Re=120k

Run with:  .venv/bin/python analysis/airfoil_study.py
"""

import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
XFOIL = ROOT / "tools" / "xfoil"
AIRFOIL_DIR = ROOT / "analysis" / "airfoils"
RESULTS_DIR = ROOT / "analysis" / "results"
TMP_DIR = RESULTS_DIR / "xfoil_tmp"
POLAR_DIR = RESULTS_DIR / "airfoil_polars"
JSON_PATH = RESULTS_DIR / "airfoil_study.json"
SUMMARY_PATH = RESULTS_DIR / "airfoil_summary.md"
PNG_PATH = RESULTS_DIR / "airfoil_polars.png"

AIRFOILS = [
    "mh45", "mh60", "mh61", "mh62", "mh64",
    "s5010", "s5020", "eh1590", "e184", "e186",
    "phoenix", "clarky",
]
REYNOLDS = [70_000, 120_000, 200_000, 300_000]
NCRIT = 9
MACH = 0.0
NPANEL = 160
ITER_LIMIT = 200
ALPHA_UP = [i * 0.5 for i in range(0, 33)]      # 0 .. 16 deg
ALPHA_DOWN = [-i * 0.5 for i in range(0, 13)]   # 0 .. -6 deg
NF_ALPHAS = [0.0, 4.0, 8.0]
MAX_ALPHA_GAP = 1.0
TIMEOUT_S = 300

GEOM_X = [0.25, 0.30, 0.70, 0.75, 0.80]

CM_TOL = 0.015
CL_TOL = 0.1


# --------------------------------------------------------------------------
# XFOIL driving
# --------------------------------------------------------------------------
def _rel(path: Path) -> str:
    return str(path.relative_to(ROOT))


def run_xfoil(name: str, re: int):
    """Run the two XFOIL sweeps for one (airfoil, Re).

    Returns (up_rows, down_rows, returncode, error).
    """
    dat = AIRFOIL_DIR / f"{name}.dat"
    if not dat.exists():
        raise FileNotFoundError(f"Airfoil file not found: {dat}")

    up_file = TMP_DIR / f"{name}_Re{re}_up.txt"
    down_file = TMP_DIR / f"{name}_Re{re}_down.txt"
    for f in (up_file, down_file):
        if f.exists():
            f.unlink()

    commands = (
        f"LOAD {_rel(dat)}\n"
        "PANE\n"
        "\n"
        "PLOP\n"
        "G F\n"
        "\n"
        "OPER\n"
        f"VISC {re}\n"
        f"ITER {ITER_LIMIT}\n"
        "VPAR\n"
        f"N {NCRIT}\n"
        "\n"
        "PACC\n"
        f"{_rel(up_file)}\n"
        "\n"
        f"ASEQ {ALPHA_UP[0]} {ALPHA_UP[-1]} 0.5\n"
        "INIT\n"
        "PACC\n"
        "PACC\n"
        f"{_rel(down_file)}\n"
        "\n"
        f"ASEQ {ALPHA_DOWN[0]} {ALPHA_DOWN[-1]} -0.5\n"
        "\n"
        "QUIT\n"
    )

    try:
        result = subprocess.run(
            [str(XFOIL)],
            input=commands,
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=TIMEOUT_S,
        )
        rc = result.returncode
        stderr_tail = result.stderr[-500:]
    except subprocess.TimeoutExpired:
        return [], [], None, f"XFOIL timeout after {TIMEOUT_S} s"

    up_rows = parse_polar(up_file)
    down_rows = parse_polar(down_file)
    error = None
    if not up_rows and not down_rows:
        error = (
            f"XFOIL produced no polar rows (returncode {rc}); "
            f"stderr: {stderr_tail!r}"
        )
    return up_rows, down_rows, rc, error


def parse_polar(path: Path):
    """Parse an XFOIL PACC polar file into a list of row dicts."""
    rows = []
    if not path.exists():
        return rows
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) < 8:
            continue
        try:
            vals = [float(p) for p in parts[:8]]
        except ValueError:
            continue
        alpha, cl, cd, cdp, cm, xtr_top, xtr_bot = vals[:7]
        rows.append(
            {
                "alpha": alpha,
                "cl": cl,
                "cd": cd,
                "cdp": cdp,
                "cm": cm,
                "xtr_top": xtr_top,
                "xtr_bot": xtr_bot,
            }
        )
    return rows


def merge_polars(up_rows, down_rows):
    """Merge the two sweeps: sort by alpha, drop duplicates (upper sweep wins)."""
    merged = {}
    for row in list(up_rows) + list(down_rows):
        key = round(row["alpha"], 3)
        if key not in merged:
            merged[key] = row
    return [merged[k] for k in sorted(merged)]


# --------------------------------------------------------------------------
# Metric helpers
# --------------------------------------------------------------------------
def _interp(points, x_key, y_key, target):
    """Linear interpolation of y at x=target over points sorted by x_key.

    Returns None unless a bracket exists whose two endpoints are at most
    MAX_ALPHA_GAP apart in alpha.
    """
    for p0, p1 in zip(points, points[1:]):
        x0, x1 = p0[x_key], p1[x_key]
        if x0 == x1:
            continue
        if not (min(x0, x1) <= target <= max(x0, x1)):
            continue
        if abs(p1["alpha"] - p0["alpha"]) > MAX_ALPHA_GAP + 1e-9:
            continue
        t = (target - x0) / (x1 - x0)
        return p0[y_key] + t * (p1[y_key] - p0[y_key])
    return None


def _alpha_zero_lift(rows):
    """Zero-lift alpha by linear interpolation of the bracketing points."""
    for p0, p1 in zip(rows, rows[1:]):
        c0, c1 = p0["cl"], p1["cl"]
        if c0 == c1:
            continue
        if not (min(c0, c1) <= 0.0 <= max(c0, c1)):
            continue
        if abs(p1["alpha"] - p0["alpha"]) > MAX_ALPHA_GAP + 1e-9:
            continue
        t = (0.0 - c0) / (c1 - c0)
        return p0["alpha"] + t * (p1["alpha"] - p0["alpha"])
    return None


def _ascending_branch(rows):
    """Rows from the start of the sweep up to and including the cl_max point."""
    if not rows:
        return []
    imax = max(range(len(rows)), key=lambda i: rows[i]["cl"])
    branch = rows[: imax + 1]
    branch = sorted(branch, key=lambda r: r["cl"])
    unique = []
    for r in branch:
        if unique and abs(r["cl"] - unique[-1]["cl"]) < 1e-9:
            continue
        unique.append(r)
    return unique


def compute_metrics(rows):
    """Metrics from the converged (merged) rows only."""
    metrics = {
        "cl_max": None,
        "alpha_clmax_deg": None,
        "stall_drop": None,
        "alpha_L0_deg": None,
        "cm0": None,
        "cm_at_cl_0.3": None,
        "cd_at_cl_0.2": None,
        "cd_at_cl_0.3": None,
        "cd_at_cl_0.4": None,
        "cd_at_cl_0.5": None,
        "cl_cd_max": None,
        "cl_at_cl_cd_max": None,
        "cl15_cd_max": None,
        "cl_at_cl15_cd_max": None,
        "cl_alpha_per_rad": None,
        "alpha_clmax_plus_3_deg": None,
        "n_converged": len(rows),
    }
    if not rows:
        return metrics

    clmax_row = max(rows, key=lambda r: r["cl"])
    clmax = clmax_row["cl"]
    a_clmax = clmax_row["alpha"]
    metrics["cl_max"] = clmax
    metrics["alpha_clmax_deg"] = a_clmax

    target_a = round(a_clmax + 3.0, 3)
    metrics["alpha_clmax_plus_3_deg"] = target_a
    row3 = next((r for r in rows if abs(r["alpha"] - target_a) < 1e-6), None)
    if row3 is not None:
        metrics["stall_drop"] = clmax - row3["cl"]

    metrics["alpha_L0_deg"] = _alpha_zero_lift(rows)

    branch = _ascending_branch(rows)
    if branch:
        metrics["cm0"] = _interp(branch, "cl", "cm", 0.0)
        metrics["cm_at_cl_0.3"] = _interp(branch, "cl", "cm", 0.3)
        for cl_t in (0.2, 0.3, 0.4, 0.5):
            metrics[f"cd_at_cl_{cl_t}"] = _interp(branch, "cl", "cd", cl_t)

    best_ld = None
    best_ld_cl = None
    best_c15d = None
    best_c15d_cl = None
    for r in rows:
        if r["cd"] <= 0:
            continue
        ld = r["cl"] / r["cd"]
        if best_ld is None or ld > best_ld:
            best_ld, best_ld_cl = ld, r["cl"]
        if r["cl"] <= 0:
            continue  # cl^1.5 is only real for positive cl
        c15d = (r["cl"] ** 1.5) / r["cd"]
        if best_c15d is None or c15d > best_c15d:
            best_c15d, best_c15d_cl = c15d, r["cl"]
    metrics["cl_cd_max"] = best_ld
    metrics["cl_at_cl_cd_max"] = best_ld_cl
    metrics["cl15_cd_max"] = best_c15d
    metrics["cl_at_cl15_cd_max"] = best_c15d_cl

    fit_rows = [r for r in rows if 0.0 <= r["alpha"] <= 4.0]
    if len(fit_rows) >= 2:
        a_rad = np.radians([r["alpha"] for r in fit_rows])
        cls = np.array([r["cl"] for r in fit_rows])
        metrics["cl_alpha_per_rad"] = float(np.polyfit(a_rad, cls, 1)[0])

    return metrics


# --------------------------------------------------------------------------
# NeuralFoil cross-check
# --------------------------------------------------------------------------
def neuralfoil_crosscheck(airfoil, rows, re):
    merged = {round(r["alpha"], 3): r for r in rows}
    nf = airfoil.get_aero_from_neuralfoil(
        alpha=np.array(NF_ALPHAS), Re=float(re), mach=MACH,
        n_crit=float(NCRIT), model_size="large",
    )
    out = {"alpha_deg": {}, "flagged": False, "flag_reasons": []}
    for i, a in enumerate(NF_ALPHAS):
        xf_row = merged.get(round(a, 3))
        nf_vals = {
            "cl": float(nf["CL"][i]),
            "cd": float(nf["CD"][i]),
            "cm": float(nf["CM"][i]),
        }
        entry = {"neuralfoil": nf_vals, "xfoil": None, "delta": None}
        if xf_row is not None:
            xf_vals = {"cl": xf_row["cl"], "cd": xf_row["cd"], "cm": xf_row["cm"]}
            delta = {
                "cl": xf_vals["cl"] - nf_vals["cl"],
                "cd": xf_vals["cd"] - nf_vals["cd"],
                "cm": xf_vals["cm"] - nf_vals["cm"],
            }
            entry["xfoil"] = xf_vals
            entry["delta"] = delta
            if abs(delta["cm"]) > CM_TOL:
                out["flagged"] = True
                out["flag_reasons"].append(
                    f"alpha={a:g} deg: dcm={delta['cm']:+.4f} (|dcm|>{CM_TOL})"
                )
            if abs(delta["cl"]) > CL_TOL:
                out["flagged"] = True
                out["flag_reasons"].append(
                    f"alpha={a:g} deg: dcl={delta['cl']:+.4f} (|dcl|>{CL_TOL})"
                )
        else:
            out["flag_reasons"].append(
                f"alpha={a:g} deg: XFOIL point not converged, no comparison"
            )
        out["alpha_deg"][f"{a:g}"] = entry
    return out


# --------------------------------------------------------------------------
# Output helpers
# --------------------------------------------------------------------------
def fmt(value, digits):
    if value is None:
        return "null"
    return f"{value:.{digits}f}"


def _sort_key(value):
    return (value is None, -(value if value is not None else 0.0))


def write_csv(path: Path, rows):
    lines = ["alpha,cl,cd,cdp,cm,xtr_top,xtr_bot"]
    for r in rows:
        lines.append(
            f"{r['alpha']:.3f},{r['cl']:.5f},{r['cd']:.6f},{r['cdp']:.6f},"
            f"{r['cm']:.5f},{r['xtr_top']:.4f},{r['xtr_bot']:.4f}"
        )
    path.write_text("\n".join(lines) + "\n")


def write_summary(results, geometry):
    lines = []
    lines.append("# FW-1 2D airfoil trade study")
    lines.append("")
    lines.append(
        f"Generated {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')} by "
        "`analysis/airfoil_study.py`."
    )
    lines.append("")
    lines.append(
        "XFOIL 6.99: PANE (160 nodes), viscous, ITER 200, Ncrit = 9, Mach = 0. "
        "Sweeps 0..+16 deg and 0..-6 deg at 0.5 deg step (separate PACC files, "
        "INIT between sweeps), merged and de-duplicated. Interpolated metrics are "
        "null when the bracketing points are more than 1.0 deg apart in alpha. "
        "`stall_drop` is cl_max - cl(alpha_clmax + 3 deg), null if that alpha did "
        "not converge. Tables are sorted by cm0 descending (nulls last)."
    )
    lines.append("")

    for re in REYNOLDS:
        lines.append(f"## Re = {re}")
        lines.append("")
        lines.append(
            "| name | cl_max | alpha_clmax | stall_drop | cm0 | cm@0.3 | "
            "cd@0.3 | (cl/cd)max | t/c@0.75 |"
        )
        lines.append(
            "|---|---|---|---|---|---|---|---|---|"
        )
        entries = [r for r in results if r["Re"] == re]
        entries.sort(key=lambda r: _sort_key(r["metrics"]["cm0"]))
        for r in entries:
            m = r["metrics"]
            tc = geometry[r["airfoil"]]["t_over_c"]["0.75"]
            lines.append(
                f"| {r['airfoil']} | {fmt(m['cl_max'], 3)} | "
                f"{fmt(m['alpha_clmax_deg'], 2)} | {fmt(m['stall_drop'], 3)} | "
                f"{fmt(m['cm0'], 3)} | {fmt(m['cm_at_cl_0.3'], 3)} | "
                f"{fmt(m['cd_at_cl_0.3'], 4)} | {fmt(m['cl_cd_max'], 1)} | "
                f"{fmt(tc, 3)} |"
            )
        lines.append("")

    lines.append("## Non-converged points")
    lines.append("")
    lines.append(
        "Count of requested alphas (out of 45 unique: -6..+16 deg, step 0.5) "
        "missing from the merged polar, i.e. not converged in either sweep. "
        "Per-sweep alpha lists are in `airfoil_study.json` "
        "(`nonconverged_up_deg` / `nonconverged_down_deg`)."
    )
    lines.append("")
    header = "| name | " + " | ".join(f"Re={re}" for re in REYNOLDS) + " | total |"
    lines.append(header)
    lines.append("|---|" + "---|" * (len(REYNOLDS) + 1))
    for name in AIRFOILS:
        counts = []
        for re in REYNOLDS:
            r = next(x for x in results if x["airfoil"] == name and x["Re"] == re)
            counts.append(len(r["metrics"]["nonconverged_alpha_deg"]))
        total = sum(counts)
        lines.append(
            f"| {name} | " + " | ".join(str(c) for c in counts) + f" | {total} |"
        )
    lines.append("")

    lines.append("## Cross-check flags (XFOIL - NeuralFoil)")
    lines.append("")
    lines.append(
        "Flagged when |dcm| > 0.015 or |dcl| > 0.1 at alpha = 0, 4 or 8 deg "
        "(NeuralFoil, model_size=\"large\")."
    )
    lines.append("")
    flagged = [r for r in results if r["neuralfoil_crosscheck"]["flagged"]]
    if not flagged:
        lines.append("No flagged discrepancies.")
    else:
        lines.append("| name | Re | alpha | dcl | dcd | dcm |")
        lines.append("|---|---|---|---|---|---|")
        for r in flagged:
            cc = r["neuralfoil_crosscheck"]
            for a_key, entry in cc["alpha_deg"].items():
                d = entry["delta"]
                if d is None:
                    continue
                if abs(d["cm"]) > CM_TOL or abs(d["cl"]) > CL_TOL:
                    lines.append(
                        f"| {r['airfoil']} | {r['Re']} | {a_key} | "
                        f"{d['cl']:+.4f} | {d['cd']:+.5f} | {d['cm']:+.4f} |"
                    )
    lines.append("")

    SUMMARY_PATH.write_text("\n".join(lines) + "\n")


def write_plot(polars):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    cmap = plt.get_cmap("tab20")
    for i, name in enumerate(AIRFOILS):
        rows = polars.get((name, 120_000), [])
        if not rows:
            continue
        alpha = [r["alpha"] for r in rows]
        cl = [r["cl"] for r in rows]
        cd = [r["cd"] for r in rows]
        cm = [r["cm"] for r in rows]
        ld = [r["cl"] / r["cd"] if r["cd"] > 0 else np.nan for r in rows]
        color = cmap(i % 20)
        axes[0, 0].plot(alpha, cl, "-o", ms=2.5, lw=1.2, color=color, label=name)
        axes[0, 1].plot(cd, cl, "-o", ms=2.5, lw=1.2, color=color, label=name)
        axes[1, 0].plot(alpha, cm, "-o", ms=2.5, lw=1.2, color=color, label=name)
        axes[1, 1].plot(alpha, ld, "-o", ms=2.5, lw=1.2, color=color, label=name)

    titles = [
        ("alpha [deg]", "cl", "cl - alpha"),
        ("cd [-]", "cl", "cl - cd"),
        ("alpha [deg]", "cm", "cm - alpha"),
        ("alpha [deg]", "cl/cd", "cl/cd - alpha"),
    ]
    for ax, (xl, yl, title) in zip(axes.ravel(), titles):
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=7, fontsize=8, frameon=False)
    fig.suptitle("FW-1 airfoil polars, Re = 120000, Ncrit = 9, Mach = 0")
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(PNG_PATH, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main() -> None:
    import aerosandbox as asb

    if not XFOIL.exists():
        raise FileNotFoundError(f"XFOIL binary not found: {XFOIL}")
    for name in AIRFOILS:
        dat = AIRFOIL_DIR / f"{name}.dat"
        if not dat.exists():
            raise FileNotFoundError(f"Airfoil file not found: {dat}")

    TMP_DIR.mkdir(parents=True, exist_ok=True)
    POLAR_DIR.mkdir(parents=True, exist_ok=True)

    geometry = {}
    asb_airfoils = {}
    for name in AIRFOILS:
        af = asb.Airfoil(name=name, coordinates=str(AIRFOIL_DIR / f"{name}.dat"))
        asb_airfoils[name] = af
        thickness = af.local_thickness(x_over_c=np.array(GEOM_X))
        geometry[name] = {
            "t_over_c": {f"{x:.2f}": float(t) for x, t in zip(GEOM_X, thickness)}
        }

    # run all XFOIL cases in parallel (each case has its own temp files)
    from concurrent.futures import ThreadPoolExecutor
    jobs = [(n, r) for n in AIRFOILS for r in REYNOLDS]
    with ThreadPoolExecutor(max_workers=10) as ex:
        xf = dict(zip(jobs, ex.map(lambda j: run_xfoil(*j), jobs)))

    results = []
    polars = {}
    for name in AIRFOILS:
        for re in REYNOLDS:
            print(f"[xfoil] {name}  Re={re}", flush=True)
            up_rows, down_rows, rc, error = xf[(name, re)]

            up_keys = {round(a, 3) for a in ALPHA_UP}
            down_keys = {round(a, 3) for a in ALPHA_DOWN}
            up_conv = {round(r["alpha"], 3) for r in up_rows}
            down_conv = {round(r["alpha"], 3) for r in down_rows}
            nonconv_up = sorted(up_keys - up_conv)
            nonconv_down = sorted(down_keys - down_conv)

            merged = merge_polars(up_rows, down_rows)
            merged_keys = {round(r["alpha"], 3) for r in merged}
            requested = up_keys | down_keys
            nonconv = sorted(requested - merged_keys)
            polars[(name, re)] = merged

            metrics = compute_metrics(merged)
            metrics["n_requested"] = len(requested)
            metrics["n_converged"] = len(merged)
            metrics["nonconverged_alpha_deg"] = nonconv
            metrics["nonconverged_up_deg"] = nonconv_up
            metrics["nonconverged_down_deg"] = nonconv_down

            if merged:
                crosscheck = neuralfoil_crosscheck(asb_airfoils[name], merged, re)
            else:
                crosscheck = {
                    "alpha_deg": {},
                    "flagged": False,
                    "flag_reasons": ["no converged XFOIL points"],
                }

            write_csv(POLAR_DIR / f"{name}_Re{re}.csv", merged)

            results.append(
                {
                    "airfoil": name,
                    "Re": re,
                    "xfoil_returncode": rc,
                    "error": error,
                    "metrics": metrics,
                    "neuralfoil_crosscheck": crosscheck,
                    "polar_csv": str(
                        (POLAR_DIR / f"{name}_Re{re}.csv").relative_to(ROOT)
                    ),
                }
            )
            if error:
                print(f"  ! {error}", flush=True)
            print(
                f"  converged {len(merged)}/{len(requested)}, "
                f"cl_max={metrics['cl_max']}, nonconv={nonconv}",
                flush=True,
            )

    payload = {
        "meta": {
            "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "script": "analysis/airfoil_study.py",
            "xfoil_version": "6.99",
            "ncrit": NCRIT,
            "mach": MACH,
            "npanel": NPANEL,
            "iter_limit": ITER_LIMIT,
            "reynolds": REYNOLDS,
            "alpha_up_deg": ALPHA_UP,
            "alpha_down_deg": ALPHA_DOWN,
            "max_interp_alpha_gap_deg": MAX_ALPHA_GAP,
            "neuralfoil_alphas_deg": NF_ALPHAS,
            "crosscheck_thresholds": {"abs_dcm": CM_TOL, "abs_dcl": CL_TOL},
        },
        "airfoils": AIRFOILS,
        "reference_airfoil": "clarky",
        "geometry": geometry,
        "results": results,
    }
    JSON_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    write_summary(results, geometry)
    write_plot(polars)

    n_flagged = sum(1 for r in results if r["neuralfoil_crosscheck"]["flagged"])
    print(f"\nWrote {JSON_PATH}")
    print(f"Wrote {SUMMARY_PATH}")
    print(f"Wrote {PNG_PATH}")
    print(f"Polar CSVs in {POLAR_DIR}")
    print(f"Flagged (airfoil, Re) cross-check pairs: {n_flagged}")


if __name__ == "__main__":
    main()
