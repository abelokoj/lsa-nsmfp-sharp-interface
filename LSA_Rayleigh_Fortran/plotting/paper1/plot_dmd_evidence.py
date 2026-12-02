"""
plot_dmd_evidence.py
====================
Redesigned Paper 1 Fig. 6 (DMD singular values, complex eigenvalues,
window/rank sensitivity, and reduced-map residual at k R_0 = 0.7) in the
plot-cld5-publication-quality house style (pub_style.py).

Usage:
    python code/plot_dmd_evidence.py [--snapshot PATH] [--outdir figures]
"""
import argparse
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
from pub_style import apply_style, cm_both, cm_x, cm_y, savefig_all, subcaption, PALETTE
import confined_dispersion as cd

apply_style()

OH, RHO2, MU2, RW = 0.02, 1.225e-3, 2.6e-4, 4.0
GREY = "0.35"


def keyvals(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            if "=" in line:
                k, v = line.split("=", 1)
                d[k.strip()] = v.strip()
    return d


def build(snapshot=DEFAULT_SNAP, outdir=DEFAULT_OUT, basename="ch5_dmd_evidence"):
    os.makedirs(outdir, exist_ok=True)
    case = os.path.join(snapshot, "analysis", "sw070_16")
    k = 0.7
    s_exact = cd.growth_rate(k, OH, RHO2, MU2, RW)
    dt = float(keyvals(os.path.join(case, "dmd", "summary.txt"))["dt"])
    t_rec = np.loadtxt(os.path.join(snapshot, "records", "sw070_16.dat"), comments="#")[:, 0]

    sv_u = np.loadtxt(os.path.join(case, "dmd", "singular_values.txt"), comments="#", ndmin=2)
    sv_l = np.loadtxt(os.path.join(case, "dmd_ls", "singular_values.txt"), comments="#", ndmin=2)
    ef = np.loadtxt(os.path.join(case, "dmd", "eigenvalues.txt"), comments="#", ndmin=2)
    e8 = np.loadtxt(os.path.join(case, "studies", "modes", "eigenvalues.txt"), comments="#", ndmin=2)

    fig, ax = plt.subplots(2, 2, figsize=(7.4, 6.4))

    # (a) Singular values
    a = ax[0, 0]
    a.semilogy(sv_u[:, 0], sv_u[:, 2], "o", ms=3.2, color=PALETTE[0], label="velocity")
    a.semilogy(sv_l[:, 0], sv_l[:, 2], "s", ms=3.2, mfc="none", mew=0.9, color=PALETTE[1],
               label="level set (band)")
    a.axvline(8, color=GREY, lw=0.8, ls=":")
    a.text(9.0, 2.0e-8, r"$r = 8$", color=GREY, fontsize=8, va="bottom")
    a.set_xlim(0.0, 50.0)
    a.set_ylim(5.0e-10, 3.0)
    a.set_xlabel(r"index $i$")
    a.set_ylabel(r"$\sigma_i / \sigma_1$")
    a.legend(frameon=False, loc="upper right")
    cm_x(a)
    subcaption(a, r"(a) singular values", loc="left")

    # (b) Eigenvalues mu_j
    a = ax[0, 1]
    th = np.linspace(0, 2 * np.pi, 400)
    a.plot(np.cos(th), np.sin(th), color="0.55", lw=0.75, zorder=1)
    mu_f = ef[:, 3] * np.exp(1j * ef[:, 4])
    mu_8 = e8[:, 3] * np.exp(1j * e8[:, 4])
    mu_ex = np.exp(s_exact * dt)
    a.plot(mu_f.real, mu_f.imag, "x", ms=4.2, mew=0.9, color="0.30", label="full rank (49)", zorder=2)
    a.plot(mu_8.real, mu_8.imag, "o", ms=4.8, mfc="none", mew=1.0, color=PALETTE[0], label="rank 8", zorder=3)
    a.plot([mu_ex], [0.0], "*", ms=8.5, color=PALETTE[1], label=r"exact $e^{s\tau}$", zorder=4)
    a.set_xlim(0.42, 1.25)
    a.set_ylim(-0.46, 0.46)
    a.set_aspect("equal", adjustable="box")
    a.set_xlabel(r"$\mathrm{Re}\,\mu$")
    a.set_ylabel(r"$\mathrm{Im}\,\mu$")
    a.legend(frameon=False, loc="center left")
    cm_both(a)
    subcaption(a, r"(b) eigenvalues $\mu_j$", loc="left")

    # (c) Growth rate & (d) residual across windows
    rows = np.genfromtxt(os.path.join(case, "converge.csv"), delimiter=",", names=True)
    rows = rows[rows["stride"] == 1]
    wins = sorted(set(zip(rows["start"].astype(int), rows["n_snap"].astype(int))))

    a, b = ax[1, 0], ax[1, 1]
    a.axhspan(-1.0, 1.0, color="0.93", zorder=0)
    a.axhline(0.0, color="k", lw=0.7, zorder=1)

    other_styles = [
        (PALETTE[0], "-", "s"),
        (PALETTE[2], "--", "^"),
        (PALETTE[4], "-.", "v"),
        (PALETTE[5], ":", "D"),
        (PALETTE[6], "--", "P"),
        (PALETTE[7], "-.", "X"),
    ]
    handles = []
    oi = 0
    for st, n in wins:
        sel = (rows["start"] == st) & (rows["n_snap"] == n)
        rk, g, res = rows["rank"][sel], rows["growth"][sel], rows["residual"][sel]
        o = np.argsort(rk)
        adopted = (st == 111 and n == 50)
        t0_phys = t_rec[st - 1] if (st - 1) < len(t_rec) else st * dt

        if adopted:
            col, ls, mk, lw, ms, zo, mfc = PALETTE[1], "-", "o", 2.0, 4.4, 5, PALETTE[1]
            lbl = rf"$t_0 = {t0_phys:.1f}\,t_\sigma$, $N = {n}$ (used)"
        else:
            col, ls, mk = other_styles[oi % len(other_styles)]
            oi += 1
            lw, ms, zo, mfc = 0.95, 3.3, 3, "none"
            lbl = rf"$t_0 = {t0_phys:.1f}\,t_\sigma$, $N = {n}$"

        h, = a.plot(rk[o], 100.0 * (g[o] / s_exact - 1.0), color=col, ls=ls, lw=lw,
                    marker=mk, ms=ms, mfc=mfc, mew=0.9, zorder=zo)
        b.semilogy(rk[o], res[o], color=col, ls=ls, lw=lw,
                   marker=mk, ms=ms, mfc=mfc, mew=0.9, zorder=zo)
        handles.append((h, lbl))

    a.set_xscale("log")
    a.set_xlim(3.2, 130.0)
    a.set_ylim(-10.0, 6.2)
    a.set_xlabel("truncation rank")
    a.set_ylabel("departure from theory (%)")
    cm_y(a)
    subcaption(a, r"(c) growth rate across windows ($\pm 1\%$ shaded)", loc="left")

    b.set_xscale("log")
    b.set_xlim(3.2, 130.0)
    b.set_ylim(4.0e-8, 1.2e-2)
    b.set_xlabel("truncation rank")
    b.set_ylabel("reduced-map residual")
    subcaption(b, r"(d) reduced-map residual", loc="left")

    fig.legend([h for h, _ in handles], [l for _, l in handles],
               loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=[0.0, 0.11, 1.0, 1.0])
    savefig_all(fig, basename, outdir=outdir, close=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--snapshot", default=DEFAULT_SNAP)
    ap.add_argument("--outdir", default=DEFAULT_OUT)
    ap.add_argument("--basename", default="ch5_dmd_evidence")
    args = ap.parse_args()
    build(args.snapshot, args.outdir, args.basename)


if __name__ == "__main__":
    main()
