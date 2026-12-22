"""Paper 4: write broadband_modes.txt for design W (weighted amplitudes, Schroeder phases).

The solver fork https://github.com/abelokoj/amrex_implicit_interfaces, branch lsa-papers-456, reads broadband_modes.txt
when ns.radblob3 = -N (the patch in solver_patches/ covers only equal harmonics, ns.radblob3 = N):
the interface is r = xblob + radblob * sum_j w_j sin(2 pi n_j z / yblob + phi_j).

Design W (window model of design_windows.py, L = 72 R0, harmonics 1 to 11): the amplitude of harmonic n is
cap / cosh(s_n T), normalized so the largest is cap and clipped below at floor, with Schroeder phases for these
unequal amplitudes. T is the value that maximizes the number of usable, then good, harmonics. The weights w_j are
the amplitudes divided by cap, so the deck sets radblob = cap (and radblob = 0 in the unperturbed twin).
Run: python make_mode_table.py. It rewrites broadband_modes_designW.txt beside this script; copy that file to
broadband_modes.txt in the run directory.
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import design_windows as dw  # noqa: E402

L, NS, CAP, FLOOR = 72.0, np.arange(1, 12), 2.5e-3, 1e-4
OUT = os.path.join(HERE, "broadband_modes_designW.txt")


def amplitudes(T, s):
    a = 1.0 / np.cosh(s * T)
    return np.clip(CAP * a / a.max(), FLOOR, CAP)


def score(d):
    ef = np.array([r[5] for r in d["rows"]])
    return int((ef >= 0.5).sum()), int((ef >= 1).sum())


s = np.array([dw.growth_rate(2 * np.pi * n / L, dw.OH, dw.RHO2, dw.MU2, dw.RW) for n in NS])
best = max(((score(dw.design(L, NS, amplitudes(T, s))), -T, T) for T in np.arange(0.0, 80.0, 2.0)))
T = best[2]
amps = amplitudes(T, s)
phases = dw.schroeder(amps)
d = dw.design(L, NS, amps)
w = amps / CAP

# self-checks: the table reproduces the design's initial peak, and design W beats the planned run (3 usable)
th = np.linspace(0, 2 * np.pi, 8192, endpoint=False)
peak = np.abs(CAP * (w @ np.sin(np.outer(NS, th) + phases[:, None]))).max()
assert abs(peak - d["peak0"]) < 1e-3 * d["peak0"], (peak, d["peak0"])
assert score(d)[0] >= 8, score(d)

with open(OUT, "w", newline="\n") as f:
    f.write("# Paper 4 design W: L = 72 R0 (ns.yblob = 72), harmonics 1-11, Schroeder phases\n")
    f.write(f"# deck: ns.radblob3 = -{len(NS)}, ns.radblob = {CAP:g} (0 in the twin); amplitude of harmonic n = radblob * w\n")
    f.write(f"# amplitudes cap/cosh(s_n T), T = {T:g} t_sigma, clipped at {FLOOR:g}; initial peak {d['peak0']:.4f} R0\n")
    f.write(f"# window model: usable {score(d)[0]}, good {score(d)[1]} of {len(NS)}; run ends near t = {d['tend']:.2f} t_sigma\n")
    f.write("#  n        w                phi (rad)\n")
    for n, wi, ph in zip(NS, w, phases):
        f.write(f"{n:4d}  {wi:.12e}  {ph:.12e}\n")
dw.show(dict(d, label=f"W. written to {os.path.relpath(OUT)}"))
