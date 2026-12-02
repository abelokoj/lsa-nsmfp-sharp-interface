"""
plot_campaign_dispersion.py
===========================
Redesigned Paper 1 Fig. 5 (16-cell dispersion sweep and departures against
the confined two-fluid relation) in the plot-cld5-publication-quality house
style (pub_style.py).

Usage:
    python code/plot_campaign_dispersion.py [--snapshot PATH] [--outdir figures]
"""
import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DEFAULT_FORTRAN = os.environ.get(
    "LSA_FORTRAN_DIR",
    os.path.join(os.path.dirname(REPO_ROOT), "LSA_Rayleigh_Fortran"),
)
DEFAULT_SNAP = os.path.join(DEFAULT_FORTRAN, "results", "followup_2026-10-22")
DEFAULT_OUT = os.path.abspath(os.path.join(HERE, "..", "figures"))

sys.path.insert(0, HERE)
sys.path.insert(1, os.path.join(DEFAULT_FORTRAN, "plotting"))
from pub_style import apply_style, cm_both, savefig_all, subcaption, PALETTE
import confined_dispersion as cd
import dispersion

apply_style()

OH, RHO2, MU2, RW = 0.02, 1.225e-3, 2.6e-4, 4.0
SWEEP = ["sw020_16", "sw030_16", "sw040_16", "sw050_16",
         "sw060_16", "sw070_16", "sw080_16", "sw090_16"]


def build(snapshot=DEFAULT_SNAP, outdir=DEFAULT_OUT, basename="campaign_dispersion"):
    os.makedirs(outdir, exist_ok=True)
    rows = {}
    with open(os.path.join(snapshot, "analysis", "summary.csv"), newline="") as fh:
        for r in csv.DictReader(fh):
            row = {}
            for k, v in r.items():
                try:
                    row[k] = float(v)
                except (TypeError, ValueError):
                    row[k] = v if k == "label" else np.nan
            rows[r["label"]] = row

    kr = np.array([rows[c]["kr0"] for c in SWEEP])
    efolds = np.array([rows[c]["efolds"] for c in SWEEP])
    s_conf = np.array([cd.growth_rate(float(x), OH, RHO2, MU2, RW) for x in kr])

    x_grid = np.linspace(0.02, 0.995, 250)
    inv_curve = dispersion.growth_rate(x_grid)
    conf_curve = np.array([cd.growth_rate(float(x), OH, RHO2, MU2, RW) for x in x_grid])

    series = [
        ("rate_interface", "interface fit", "o", PALETTE[0]),
        ("dmd_levelset_median", "level-set DMD (narrow band)", "s", PALETTE[1]),
        ("dmd_rankscan_median", "velocity DMD", "^", PALETTE[2]),
    ]

    fig, (ax, bx) = plt.subplots(
        2, 1, figsize=(5.8, 5.6), sharex=True,
        gridspec_kw={"height_ratios": [2.05, 1.15]},
    )

    ax.plot(x_grid, inv_curve, "k--", lw=1.0, label="Rayleigh (inviscid)")
    ax.plot(x_grid, conf_curve, "k-", lw=1.1,
            label=rf"confined two-fluid ($\mathrm{{Oh}} = {OH:g}$, $R_w = 4R_0$)")

    bx.axhspan(-0.5, 0.5, color="0.93", zorder=0)
    bx.axhline(0.0, color="k", lw=0.7, zorder=1)

    for key, label, mk, col in series:
        y = np.array([rows[c][key] for c in SWEEP])
        ax.plot(kr, y, mk, color=col, ms=4.8, mfc="none", mew=1.0, label=label)
        use = (efolds >= 1.0) if key == "dmd_rankscan_median" else np.ones(len(y), bool)
        dep = 100.0 * (y[use] / s_conf[use] - 1.0)
        bx.plot(kr[use], dep, mk + "-", color=col, ms=4.8, mfc="none", mew=1.0, lw=0.85)

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 0.36)
    ax.set_ylabel(r"growth rate $s\,t_\sigma$")
    ax.legend(frameon=False, loc="lower center")
    cm_both(ax)
    subcaption(ax, r"(a) dispersion curve", loc="left")

    bx.set_xlim(0.0, 1.0)
    bx.set_ylim(-2.0, 2.0)
    bx.set_xlabel(r"wavenumber $x = kR_0$")
    bx.set_ylabel("departure (%)")
    cm_both(bx)
    subcaption(bx, r"(b) departure from confined two-fluid relation ($\pm 0.5\%$ shaded)", loc="left")

    fig.tight_layout()
    savefig_all(fig, basename, outdir=outdir, close=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--snapshot", default=DEFAULT_SNAP)
    ap.add_argument("--outdir", default=DEFAULT_OUT)
    ap.add_argument("--basename", default="campaign_dispersion")
    args = ap.parse_args()
    build(args.snapshot, args.outdir, args.basename)


if __name__ == "__main__":
    main()
