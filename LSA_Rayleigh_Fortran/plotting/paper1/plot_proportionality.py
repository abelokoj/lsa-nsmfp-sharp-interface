"""
plot_proportionality.py
=======================
Redesigned Paper 1 Fig. 4 (proportionality of interface response to amplitude)
in the plot-cld5-publication-quality house style (pub_style.py).

Usage:
    python code/plot_proportionality.py [--snapshot PATH] [--outdir figures]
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
from pub_style import apply_style, cm_both, cm_x, savefig_all, subcaption, PALETTE

apply_style()
GREY = "0.35"


def build(snapshot=DEFAULT_SNAP, outdir=DEFAULT_OUT, basename="ch5_proportionality"):
    os.makedirs(outdir, exist_ok=True)

    def load_rec(label):
        d = np.loadtxt(os.path.join(snapshot, "records", f"{label}.dat"), comments="#")
        return d[:, 0], d[:, 1]

    with open(os.path.join(snapshot, "analysis", "records", "lin100_16.csv")) as fh:
        thi_big = float(next(csv.DictReader(fh))["t_hi"])

    t0, a0 = load_rec("sw070_16")
    t1, a1 = load_rec("lin050_16")
    t2, a2 = load_rec("lin100_16")
    t_max = max(t0.max(), t1.max(), t2.max())

    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.15))

    ax = axs[0]
    ax.semilogy(t0, a0 / 2.5e-3, "-", color=PALETTE[0], lw=1.6,
                label=r"$\varepsilon = 2.5\times 10^{-3}$", zorder=2)
    ax.semilogy(t1, a1 / 5.0e-3, "--", color=PALETTE[1], lw=1.3,
                label=r"$\varepsilon = 5.0\times 10^{-3}$", zorder=3)
    step = max(1, len(t2) // 26)
    ax.semilogy(t2[::step], (a2 / 1.0e-2)[::step], "o", color=PALETTE[2],
                ms=3.4, mfc="none", mew=0.9,
                label=r"$\varepsilon = 1.0\times 10^{-2}$", zorder=4)
    ax.axvline(thi_big, color=GREY, lw=0.85, ls="--", zorder=1)
    ax.text(thi_big - 0.25, 22.0, r"$a = 0.1 R_0$" + "\n" + r"($\varepsilon = 10^{-2}$)",
            color=GREY, ha="right", va="top", fontsize=7.5)
    ax.set_xlim(0.0, t_max)
    ax.set_ylim(0.85, 55.0)
    ax.set_xlabel(r"$t / t_\sigma$")
    ax.set_ylabel(r"$a / \varepsilon$")
    ax.legend(frameon=False, loc="upper left")
    cm_x(ax)
    subcaption(ax, r"(a) amplitude scaled by $\varepsilon$", loc="left")

    bx = axs[1]
    bx.axhspan(-0.5, 0.5, color="0.93", zorder=0)
    bx.axhline(0.0, color="k", lw=0.7, zorder=1)
    for tt, aa, eps, col, ls, lbl in (
        (t1, a1, 5.0e-3, PALETTE[1], "-", r"$\varepsilon = 5.0\times 10^{-3}$"),
        (t2, a2, 1.0e-2, PALETTE[2], "--", r"$\varepsilon = 1.0\times 10^{-2}$"),
    ):
        n = min(len(tt), len(t0))
        m = np.abs(tt[:n] - t0[:n]) < 1e-8
        dep = 100.0 * ((aa[:n] / eps)[m] / (a0[:n] / 2.5e-3)[m] - 1.0)
        bx.plot(tt[:n][m], dep, ls=ls, color=col, lw=1.35, label=lbl, zorder=3)
    bx.axvline(thi_big, color=GREY, lw=0.85, ls="--", zorder=2)
    bx.text(thi_big - 0.25, 2.75, r"$a = 0.1 R_0$" + "\n" + r"($\varepsilon = 10^{-2}$)",
            color=GREY, ha="right", va="top", fontsize=7.5)
    bx.set_xlim(0.0, t_max)
    bx.set_ylim(-0.35, 3.05)
    bx.set_xlabel(r"$t / t_\sigma$")
    bx.set_ylabel(r"departure from $\varepsilon = 2.5\times 10^{-3}$ (%)")
    bx.legend(frameon=False, loc="upper left")
    cm_both(bx)
    subcaption(bx, r"(b) departure of scaled amplitude ($\pm 0.5\%$ shaded)", loc="left")

    fig.tight_layout()
    savefig_all(fig, basename, outdir=outdir, close=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--snapshot", default=DEFAULT_SNAP)
    ap.add_argument("--outdir", default=DEFAULT_OUT)
    ap.add_argument("--basename", default="ch5_proportionality")
    args = ap.parse_args()
    build(args.snapshot, args.outdir, args.basename)


if __name__ == "__main__":
    main()
