#!/usr/bin/env python3
"""
Visualise collective-variable evolution from a PLUMED MaxEnt multi-replica run.
Supports both end-to-end distance ('ete') and radius-of-gyration ('rg') workflows;
the CV type is detected automatically from the COLVAR header.

Scans "output/md/plumed_maxent" for finished simulations (directories containing
rep*/COLVAR.* files) and generates a PNG for each one that does not already have a
plot.  Plots are written next to the simulation directory, e.g.:
    output/md/plumed_maxent/sim1/  →  output/md/plumed_maxent/sim1.png

Panels:
  Top    – Per-replica CV(t) traces + ensemble average + target (time series)
  Middle – Evolving CV distribution: 2-D histogram (time × CV) for the joint
           sample of all replicas, overlaid with a rolling ensemble mean.
  Bottom – Lambda (Lagrange multiplier) evolution per replica.
"""

import glob
import os
import sys

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------

def load_colvar(path: str) -> dict[str, np.ndarray]:
    """Parse a PLUMED COLVAR / LAGMULT file into a dict of named columns."""
    with open(path) as f:
        header = f.readline()
    if not header.startswith("#! FIELDS"):
        raise ValueError(f"Unexpected header in {path}: {header!r}")
    fields = header.split()[2:]  # strip '#! FIELDS'
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data[np.newaxis, :]
    return {f: data[:, i] for i, f in enumerate(fields)}


# Human-readable labels for supported CV types
_CV_LABELS: dict[str, str] = {
    "ete": "End-to-end distance (nm)",
    "rg":  "Radius of gyration (nm)",
}


def detect_cv(fields: list[str]) -> tuple[str, str]:
    """
    Given COLVAR field names, return (cv_col, ens_col).
    Raises ValueError if no known CV is found.
    """
    for cv in ("ete", "rg"):
        if cv in fields:
            return cv, f"ens_{cv}.{cv}"
    raise ValueError(
        f"Cannot detect CV type from COLVAR fields: {fields}. "
        "Expected a column named 'ete' or 'rg'."
    )


def find_colvar_files(prod_dir: str) -> list[tuple[int, str]]:
    """Return sorted (replica_index, path) pairs for COLVAR files."""
    results = []
    for path in glob.glob(os.path.join(prod_dir, "rep*", "COLVAR.*")):
        rep_dir = os.path.basename(os.path.dirname(path))
        try:
            idx = int(rep_dir.replace("rep", ""))
        except ValueError:
            continue
        results.append((idx, path))
    results.sort()
    return results


def find_lagmult_files(prod_dir: str) -> list[tuple[int, str]]:
    """Return sorted (replica_index, path) pairs for maxent.LAGMULT files."""
    results = []
    for path in glob.glob(os.path.join(prod_dir, "rep*", "maxent.LAGMULT.*")):
        rep_dir = os.path.basename(os.path.dirname(path))
        try:
            idx = int(rep_dir.replace("rep", ""))
        except ValueError:
            continue
        results.append((idx, path))
    results.sort()
    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

SCAN_ROOT = os.path.join("output", "md", "plumed_maxent")


def plot_simulation(prod_dir: str, out_path: str, target: float | None = None,
                    bin_dt: float | None = None) -> None:
    """Generate and save a plot for a single simulation directory."""
    colvar_files = find_colvar_files(prod_dir)
    if not colvar_files:
        print(f"  Skipping {prod_dir}: no COLVAR files found.")
        return

    n_rep = len(colvar_files)
    colors = plt.cm.tab10(np.linspace(0, 0.9, n_rep))

    # ---- load COLVAR data -------------------------------------------------
    replicas: list[dict] = []
    for idx, path in colvar_files:
        d = load_colvar(path)
        d["_rep"] = idx
        replicas.append(d)

    # ---- detect CV type ---------------------------------------------------
    cv_col, ens_col = detect_cv(list(replicas[0].keys()))
    cv_label = _CV_LABELS.get(cv_col, cv_col)

    # ---- load LAGMULT data ------------------------------------------------
    lagmult_files = find_lagmult_files(prod_dir)
    lagmults: list[dict] = []
    for idx, path in lagmult_files:
        d = load_colvar(path)
        d["_rep"] = idx
        lagmults.append(d)

    # Detect lambda column name from the first LAGMULT file (if available)
    lambda_col: str | None = None
    if lagmults:
        lambda_col = next(
            (k for k in lagmults[0] if "coupling" in k), None
        )

    time = replicas[0]["time"]  # same for all replicas
    t_max = time[-1]

    # Ensemble average is the same in every COLVAR (PLUMED broadcasts it)
    ens_cv = replicas[0][ens_col]

    # ---- figure layout ----------------------------------------------------
    fig = plt.figure(figsize=(13, 11))
    gs  = fig.add_gridspec(3, 1, hspace=0.42, height_ratios=[1.4, 1.8, 1.0])
    ax_ts  = fig.add_subplot(gs[0])   # time series
    ax_2d  = fig.add_subplot(gs[1])   # 2-D histogram
    ax_lam = fig.add_subplot(gs[2])   # lambda

    # -----------------------------------------------------------------------
    # Panel 1 – Time series
    # -----------------------------------------------------------------------
    for r, col in zip(replicas, colors):
        ax_ts.plot(r["time"], r[cv_col], color=col, lw=0.8, alpha=0.7,
                   label=f"rep{r['_rep']}")

    ax_ts.plot(time, ens_cv, color="black", lw=1.8, ls="-",
               label=f"ensemble ⟨{cv_col}⟩", zorder=5)

    if target is not None:
        ax_ts.axhline(target, color="red", ls=":", lw=1.5,
                      label=f"target {target} nm")

    ax_ts.set_xlabel("Time (ps)")
    ax_ts.set_ylabel(cv_label)
    ax_ts.set_title(f"Per-replica {cv_col}(t) and ensemble average")
    ax_ts.legend(fontsize=7, ncol=2, loc="upper right")
    ax_ts.set_xlim(0, t_max)

    # -----------------------------------------------------------------------
    # Panel 2 – 2-D histogram: sampled state density vs time
    # -----------------------------------------------------------------------
    all_time = np.concatenate([r["time"] for r in replicas])
    all_cv   = np.concatenate([r[cv_col] for r in replicas])

    n_t_bins  = min(200, len(time))
    dt_bin    = bin_dt if bin_dt else t_max / n_t_bins
    cv_min    = max(0, all_cv.min() - 0.05)
    cv_max    = all_cv.max() + 0.05
    n_cv_bins = 80

    h, t_edges, e_edges = np.histogram2d(
        all_time, all_cv,
        bins=[n_t_bins, n_cv_bins],
        range=[[0, t_max], [cv_min, cv_max]]
    )
    # Normalise each time-column to a probability density
    col_sum = h.sum(axis=1, keepdims=True)
    col_sum[col_sum == 0] = 1
    h_norm = h / col_sum

    im = ax_2d.pcolormesh(
        t_edges, e_edges, h_norm.T,
        cmap="YlOrRd",
        norm=mcolors.PowerNorm(gamma=0.4),
        shading="flat",
    )
    plt.colorbar(im, ax=ax_2d, label="Normalised density (per time bin)")

    ax_2d.plot(time, ens_cv, color="black", lw=1.5, label=f"ensemble ⟨{cv_col}⟩")
    if target is not None:
        ax_2d.axhline(target, color="red", ls=":", lw=1.5,
                      label=f"target {target} nm")

    ax_2d.set_xlabel("Time (ps)")
    ax_2d.set_ylabel(cv_label)
    ax_2d.set_title("Evolving sampled-state distribution (all replicas, normalised per time bin)")
    ax_2d.legend(fontsize=8, loc="upper right")
    ax_2d.set_xlim(0, t_max)
    ax_2d.set_ylim(cv_min, cv_max)

    # -----------------------------------------------------------------------
    # Panel 3 – Lambda (Lagrange multiplier) evolution
    # -----------------------------------------------------------------------
    if lagmults and lambda_col:
        for lm, col in zip(lagmults, colors):
            ax_lam.plot(lm["time"], lm[lambda_col], color=col, lw=0.9, alpha=0.85,
                        label=f"rep{lm['_rep']}")
        lam_t_max = lagmults[0]["time"][-1]
    else:
        ax_lam.text(0.5, 0.5, "No LAGMULT files found",
                    ha="center", va="center", transform=ax_lam.transAxes)
        lam_t_max = t_max

    ax_lam.axhline(0, color="grey", ls="--", lw=0.8)
    ax_lam.set_xlabel("Time (ps)")
    ax_lam.set_ylabel("λ")
    ax_lam.set_title("MaxEnt Lagrange multiplier per replica")
    ax_lam.legend(fontsize=7, ncol=2, loc="upper left")
    ax_lam.set_xlim(0, lam_t_max)

    # -----------------------------------------------------------------------
    # Finish
    # -----------------------------------------------------------------------
    target_str = f"  |  target = {target} nm" if target else ""
    fig.suptitle(
        f"PLUMED MaxEnt multi-replica run  ({n_rep} replicas, {t_max:.0f} ps){target_str}",
        fontsize=12, y=0.995
    )

    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out_path}")


def main():
    if not os.path.isdir(SCAN_ROOT):
        sys.exit(f"Scan root not found: {SCAN_ROOT}")

    # Structure: SCAN_ROOT / [ete|rg] / <sim> / prod / rep* / COLVAR.*
    generated = 0
    skipped = 0
    for cv_type in sorted(e.name for e in os.scandir(SCAN_ROOT) if e.is_dir()):
        cv_root = os.path.join(SCAN_ROOT, cv_type)
        sims = sorted(e.name for e in os.scandir(cv_root) if e.is_dir())
        if not sims:
            continue
        for sim_name in sims:
            prod_dir = os.path.join(cv_root, sim_name, "prod")
            out_path = os.path.join(cv_root, f"{sim_name}.png")

            if os.path.exists(out_path):
                print(f"  Skipping {cv_type}/{sim_name}: plot already exists.")
                skipped += 1
                continue

            if not os.path.isdir(prod_dir):
                print(f"  Skipping {cv_type}/{sim_name}: no prod/ directory.")
                skipped += 1
                continue

            print(f"  Plotting {cv_type}/{sim_name} …")
            plot_simulation(prod_dir, out_path)
            generated += 1

    print(f"\nDone. Generated {generated} plot(s), skipped {skipped}.")


if __name__ == "__main__":
    main()
