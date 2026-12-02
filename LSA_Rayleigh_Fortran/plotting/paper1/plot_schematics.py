"""
plot_schematics.py
==================
The two schematic figures of Paper 1, in the house style of pub_style.py (PNG at 600 dpi, PDF and SVG):

    figures/nsmfp_variants.*         Fig. 1, the continuous-twin and restarting variants of NS-MFP
    figures/ch3_column_schematic.*   Fig. 3, the liquid column in its periodic domain with the no-slip wall

Both are drawings without axes, so the tick and grid rules of the style do not apply; fonts, sizes and colours do.

    python plot_schematics.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
import numpy as np

from pub_style import apply_style, savefig_all, subcaption, PALETTE

apply_style()

FIGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "figures")
BASE = PALETTE[3]      # black  #000000
PERT = PALETTE[0]      # azure  #009AFA
DIFF = PALETTE[1]      # red    #FF0000
INIT = PALETTE[2]      # green  #3EA44E (paired with dashes + open circles)
GREY = "0.35"
TILE_BG = "0.965"
TILE_EC = "0.78"
ARROW_MS = 8.0         # every arrowhead is the filled "-|>" head at this size


def state_axis(ax, x_axis, y_max):
    """Vertical 'state S' axis on the left, with the same filled arrowhead as every other arrow."""
    ax.annotate(
        "", xy=(x_axis, y_max * 0.94), xytext=(x_axis, -0.05),
        arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.8, mutation_scale=ARROW_MS),
    )
    ax.text(x_axis - 0.13, y_max * 0.46, r"state $S$", color=GREY, rotation=90,
            ha="center", va="center", fontsize=9)


def variants(basename="nsmfp_variants"):
    fig, axs = plt.subplots(2, 1, figsize=(6.6, 4.55))

    n_cycles = 5
    a_start = 0.16
    rate = 0.44
    y_end = a_start * np.exp(rate * n_cycles)

    # Identical x and y ranges across both panels for direct visual comparison
    x_end = 5.45
    x_axis = -0.34
    x_min = -0.58
    x_max = x_end + 2.05
    y_min = -0.60
    y_max = y_end * 1.24

    # ------------------------------------------------------------------
    # (a) Continuous twin
    # ------------------------------------------------------------------
    ax = axs[0]
    t = np.linspace(0.0, x_end, 400)
    y_p = a_start * np.exp(rate * (t / x_end * n_cycles))

    state_axis(ax, x_axis, y_max)
    ax.annotate(
        "", xy=(x_end + 0.34, 0.0), xytext=(x_axis, 0.0),
        arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.75, mutation_scale=ARROW_MS),
    )
    ax.text(x_end + 0.40, 0.0, r"$t$", color=GREY, ha="left", va="center", fontsize=9)

    ax.plot(t, np.zeros_like(t), color=BASE, lw=1.3, zorder=3)
    ax.plot(t, y_p, color=PERT, lw=1.6, zorder=4)

    dx_a = x_end / n_cycles
    for k in range(n_cycles + 1):
        xk = k * dx_a
        yk = a_start * np.exp(rate * k)
        ax.plot([xk, xk], [0.0, yk], color=DIFF, lw=1.1, zorder=5)
        ax.plot([xk, xk], [-0.05, 0.0], color=GREY, lw=0.65)
        lbl = r"$0$" if k == 0 else (r"$\tau$" if k == 1 else rf"${k}\tau$")
        ax.text(xk, -0.14, lbl, color=GREY, ha="center", va="top", fontsize=8)

    ax.text(-0.08, 0.03, r"$\bar{S}$", color=BASE, ha="right", va="bottom", fontsize=8.5)

    ax.annotate(
        "", xy=(dx_a, -0.37), xytext=(0.0, -0.37),
        arrowprops=dict(arrowstyle="<|-|>", color=GREY, lw=0.7, mutation_scale=ARROW_MS),
    )
    ax.text(0.5 * dx_a, -0.42, r"sampling interval $\tau$", color=GREY,
            ha="center", va="top", fontsize=7.5)

    ax.text(x_end + 0.16, y_end * 0.56,
            r"$\delta S^{(k)} = S_p(k\tau) - S_b(k\tau)$",
            color=DIFF, ha="left", va="center", fontsize=8)

    handles_a = [
        Line2D([0], [0], color=BASE, lw=1.3, label=r"twin run $S_b(t)$"),
        Line2D([0], [0], color=PERT, lw=1.6, label=r"perturbed run $S_p(t)$"),
        Line2D([0], [0], color=DIFF, lw=1.1, label=r"snapshot difference $\delta S^{(k)}$"),
    ]
    ax.legend(handles=handles_a, loc="upper left", bbox_to_anchor=(0.07, 0.99), frameon=False)
    subcaption(ax, r"(a) continuous twin: two runs advanced together, sampled every $\tau$", loc="left")
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.axis("off")

    # ------------------------------------------------------------------
    # (b) Restarting variant
    # ------------------------------------------------------------------
    ax = axs[1]
    state_axis(ax, x_axis, y_max)

    gap = 0.48
    w = (x_end - (n_cycles - 1) * gap) / n_cycles
    step = w + gap

    for k in range(n_cycles):
        x0 = k * step
        x1 = x0 + w
        a0_raw = a_start * np.exp(rate * k)
        a0 = a0_raw if k == 0 else a0_raw * 0.945
        a1 = a0_raw * np.exp(rate)

        tile_top = max(a1 + 0.12, 0.46)
        tile = FancyBboxPatch(
            (x0 - 0.055, -0.09), w + 0.11, tile_top + 0.09,
            boxstyle="round,pad=0.02,rounding_size=0.05",
            facecolor=TILE_BG, edgecolor=TILE_EC, linewidth=0.75, zorder=1,
        )
        ax.add_patch(tile)

        tt = np.linspace(x0, x1, 60)
        frac = (tt - x0) / w
        yy = a0 * np.exp(np.log(a1 / a0) * frac)

        ax.plot([x0, x1], [0.0, 0.0], color=BASE, lw=1.3, zorder=3)
        ax.plot(tt, yy, color=PERT, lw=1.6, zorder=4)

        if k == 0:  # the initial perturbation, the only member that is rescaled
            ax.plot([x0, x0], [0.0, a0], linestyle=":", color=BASE, lw=1.0, zorder=5)
            ax.plot(x0, a0, "s", color=BASE, mfc="white", mew=0.9, ms=3.4, zorder=6)
        else:
            ax.plot([x0, x0], [0.0, a0], linestyle="--", color=INIT, lw=1.15, zorder=5)
            ax.plot(x0, a0, "o", color=INIT, mfc="white", mew=1.0, ms=3.4, zorder=6)

        ax.plot([x1, x1], [0.0, a1], color=DIFF, lw=1.1, zorder=5)

        ax.text(0.5 * (x0 + x1), -0.17, rf"cycle ${k}$", color=GREY,
                ha="center", va="top", fontsize=8)

        if k < n_cycles - 1:
            nx0 = (k + 1) * step
            na0 = a1 * 0.945
            ax.annotate(
                "", xy=(nx0 - 0.04, na0), xytext=(x1 + 0.04, a1),
                arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.8,
                                mutation_scale=ARROW_MS, connectionstyle="arc3,rad=-0.28"),
                zorder=6,
            )
            xm = 0.5 * (x1 + nx0)
            ym = 0.5 * (a1 + na0) + 0.075
            ax.text(
                xm, ym, r"$P$", color=BASE, ha="center", va="center", fontsize=7.5,
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec=TILE_EC, lw=0.65),
                zorder=7,
            )

    ax.text(-0.10, 0.03, r"$\bar{S}$", color=BASE, ha="right", va="bottom", fontsize=8.5)

    ax.annotate(
        "", xy=(w, -0.37), xytext=(0.0, -0.37),
        arrowprops=dict(arrowstyle="<|-|>", color=GREY, lw=0.7, mutation_scale=ARROW_MS),
    )
    ax.text(0.5 * w, -0.42, r"duration $\tau$", color=GREY,
            ha="center", va="top", fontsize=7.5)

    ax.text(x_end + 0.16, y_end * 0.56,
            r"$\delta S^{(k+1)} = N^{(M)}(\bar{S} + P\,\delta S^{(k)})$" + "\n"
            + r"$\qquad\quad -\, N^{(M)}(\bar{S})$",
            color=DIFF, ha="left", va="center", fontsize=8, linespacing=1.4)

    handles_b = [
        Line2D([0], [0], color=BASE, lw=1.3, label=r"base run $N^{(M)}(\bar{S})$, every cycle"),
        Line2D([0], [0], color=PERT, lw=1.6, label=r"perturbed run"),
        Line2D([0], [0], color=BASE, lw=1.0, linestyle=":", marker="s", mfc="white", mew=0.9, ms=3.4,
               label=r"initial $\delta S^{(0)}$, rescaled"),
        Line2D([0], [0], color=INIT, lw=1.15, linestyle="--",
               marker="o", mfc="white", mew=1.0, ms=3.4,
               label=r"restart $\bar{S} + P\,\delta S^{(k)}$"),
        Line2D([0], [0], color=DIFF, lw=1.1, label=r"cycle output $\delta S^{(k+1)}$"),
        Line2D([0], [0], color=GREY, lw=0.85, marker=">", ms=3.5,
               label=r"band projection $P$"),
    ]
    ax.legend(handles=handles_b, loc="upper left", bbox_to_anchor=(0.07, 1.01), ncol=2, labelspacing=0.3,
              columnspacing=1.2, frameon=False)
    subcaption(ax, r"(b) restarting variant: successive cycles of length $\tau$, each from $\bar{S} + P\,\delta S^{(k)}$",
               loc="left")
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.axis("off")

    fig.tight_layout(h_pad=1.6)
    savefig_all(fig, basename, outdir=FIGS, close=True)


def column(outdir=FIGS, basename="ch3_column_schematic"):
    os.makedirs(outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(6.4, 3.05))
    z = np.linspace(0.0, 2.0 * np.pi, 400)
    r0, eps, rw = 1.0, 0.18, 1.9
    r = r0 + eps * np.cos(z)

    # Liquid fill & interfaces
    ax.fill_between(z, -r, r, color=PALETTE[0], alpha=0.14, lw=0, zorder=1)
    ax.plot(z, r, color=PALETTE[0], lw=1.6, zorder=3)
    ax.plot(z, -r, color=PALETTE[0], lw=1.6, zorder=3)

    # Unperturbed cylinder reference r = R_0 (dashed) so eta is visible
    ax.plot(z, np.full_like(z, r0), color=GREY, lw=0.8, ls="--", zorder=2)
    ax.plot(z, np.full_like(z, -r0), color=GREY, lw=0.8, ls="--", zorder=2)

    # Symmetry axis
    ax.plot(z, np.zeros_like(z), color=GREY, lw=0.85, ls="-.", zorder=2)

    # Coaxial no-slip walls with hatching
    for sgn in (+1, -1):
        ax.plot(z, np.full_like(z, sgn * rw), color="k", lw=1.4, zorder=4)
        ax.fill_between(z, sgn * rw, sgn * (rw + 0.13), color="k",
                        alpha=0.14, hatch="////", lw=0, zorder=1)

    arrow = dict(arrowstyle="<->", color="k", lw=0.85)
    ax.annotate("", xy=(0.55, rw), xytext=(0.55, 0.0), arrowprops=arrow)
    ax.text(0.66, 1.48, r"$R_w$", fontsize=9.5, va="center")

    ax.annotate("", xy=(1.57, r0), xytext=(1.57, 0.0),
                arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.75))
    ax.text(1.66, 0.48, r"$R_0$", color=GREY, fontsize=9, va="center")

    ax.annotate("", xy=(np.pi, r0 - eps), xytext=(np.pi, 0.0), arrowprops=arrow)
    ax.text(np.pi + 0.10, 0.40, r"$R_0 + \eta(z,t)$", fontsize=9, va="center")

    z_eta = 5.85
    y_bulge = r0 + eps * np.cos(z_eta)
    ax.annotate("", xy=(z_eta, y_bulge), xytext=(z_eta, r0),
                arrowprops=dict(arrowstyle="-|>", color=PALETTE[1], lw=0.95, mutation_scale=7.5))
    ax.text(z_eta + 0.12, 0.5 * (r0 + y_bulge) + 0.02, r"$\eta$",
            color=PALETTE[1], ha="left", va="center", fontsize=8.8)

    ax.text(2.35, r0 + 0.14, r"interface ($\sigma$)",
            color=PALETTE[0], ha="center", va="bottom", fontsize=8.5)

    ax.annotate("", xy=(2.0 * np.pi, -1.66), xytext=(0.0, -1.66),
                arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.8))
    ax.text(np.pi, -1.60, r"$\lambda = 2\pi / k$ (periodic)",
            ha="center", va="bottom", color=GREY, fontsize=9,
            bbox=dict(fc="white", ec="none", pad=1.2))

    ax.text(4.55, -0.45, r"liquid ($\rho_1,\ \mu_1$)", color=PALETTE[0], va="center", fontsize=9)
    ax.text(4.55, 1.48, r"gas ($\rho_2,\ \mu_2$)", color=GREY, va="center", fontsize=9)
    ax.text(2.0, 2.13, "no-slip wall", fontsize=9.5, ha="center")
    ax.text(-0.14, 0.0, "axis", color=GREY, ha="right", va="center", fontsize=9)

    ox, oy = -0.58, -1.50
    ax.annotate("", xy=(ox + 0.45, oy), xytext=(ox, oy),
                arrowprops=dict(arrowstyle="->", color="k", lw=0.8))
    ax.annotate("", xy=(ox, oy + 0.45), xytext=(ox, oy),
                arrowprops=dict(arrowstyle="->", color="k", lw=0.8))
    ax.text(ox + 0.48, oy, r"$z$", ha="left", va="center", fontsize=8.5)
    ax.text(ox, oy + 0.49, r"$r$", ha="center", va="bottom", fontsize=8.5)

    ax.set_xlim(-0.72, 2.0 * np.pi + 0.12)
    ax.set_ylim(-2.15, 2.38)
    ax.axis("off")
    fig.tight_layout()
    savefig_all(fig, basename, outdir=outdir, close=True)


if __name__ == "__main__":
    variants()
    column()
