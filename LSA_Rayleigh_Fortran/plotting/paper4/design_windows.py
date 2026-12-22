"""Paper 4 run design: usable fitting window of each harmonic in a broadband run, for candidate designs.

Model, from the single-mode sweep of the dissertation (records of sw020_16 .. sw090_16, 16 cells, eps = 2.5e-3):
- growth rates s_n from the confined two-fluid relation of Paper 2 (Oh = 0.02, rho2 = 1.225e-3, mu2 = 2.6e-4,
  wall at 4 R0), for k_n = 2 pi n / L;
- the window of harmonic n opens at t_open = c(x) / s_n, with c(x) = s * t_lo of the single-mode run at the same
  x = k R0 (2.7 to 4.0 e-folds, interpolated; held constant outside 0.2 <= x <= 0.9);
- harmonic n grows as eps_n cosh(s_n t) (interface displaced with the fluid at rest);
- the run, and every window, ends when the peak over z of the summed displacement reaches 0.1 R0.
A harmonic is usable if s_n (t_end - t_open) >= 0.5 e-folds (the flag of Paper 1), good if >= 1.
shortcut: the start-up transient of each harmonic is taken from single-mode runs; harmonics interacting nonlinearly
or exciting each other is not modelled; check with a pilot run.
Run: python design_windows.py  (uses ../confined_dispersion.py)
"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from confined_dispersion import growth_rate

OH, RHO2, MU2, RW = 0.02, 1.225e-3, 2.6e-4, 4.0
# c(x) = s * t_lo from the 16-cell sweep records, as they stood when the runs were designed; kept so that the table is reproduced
XS = np.array([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
SLO = np.array([0.136432088 * 20.9386773, 0.197700634 * 13.6469484, 0.250869094 * 10.6177825, 0.293026206 * 9.22073875,
                0.320560127 * 8.72522543, 0.328409262 * 8.96440035, 0.308924070 * 11.4125994, 0.245467699 * 16.4300747])


def c_open(x):
    return float(np.interp(x, XS, SLO))


def schroeder(amps):
    """Schroeder phases for unequal amplitudes: phi_n = phi_1 - 2 pi sum_{l<n} (n - l) p_l, p_l = a_l^2 / sum a^2."""
    p = np.asarray(amps) ** 2 / np.sum(np.asarray(amps) ** 2)
    return np.array([-2 * np.pi * sum((n - l) * p[l] for l in range(n)) for n in range(len(amps))])


def design(L, harmonics, eps, phases="schroeder", nz=4096, label=""):
    n = np.array(harmonics)
    k = 2 * np.pi * n / L
    s = np.array([growth_rate(kk, OH, RHO2, MU2, RW) for kk in k])
    amps = np.full(len(n), float(eps)) if np.isscalar(eps) else np.asarray(eps, float)
    ph = schroeder(amps) if phases == "schroeder" else np.zeros(len(n))
    th = np.linspace(0, 2 * np.pi, nz, endpoint=False)
    basis = np.sin(np.outer(n, th) + ph[:, None])                       # (harmonic, z)
    peak0 = np.abs(amps @ basis).max()
    # time at which the peak of the sum reaches 0.1 (bisection on t)
    f = lambda t: np.abs((amps * np.cosh(s * t)) @ basis).max() - 0.1
    lo, hi = 0.0, 200.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    tend = hi
    rows = []
    for i in range(len(n)):
        x = k[i]
        topen = c_open(x) / s[i]
        ef = s[i] * (tend - topen)
        rows.append((int(n[i]), x, s[i], amps[i], topen, ef))
    return dict(label=label, L=L, tend=tend, peak0=peak0, rms0=math.sqrt(0.5 * np.sum(amps ** 2)), rows=rows)


def show(d):
    print(f"\n== {d['label']}: L = {d['L']:g} R0, initial peak {d['peak0']:.4f} R0 (rms {d['rms0']:.4f}), run ends at t = {d['tend']:.2f} t_sigma")
    print(f"{'n':>3}{'kR0':>8}{'s t_sig':>9}{'eps_n':>9}{'t_open':>8}{'e-folds':>9}  verdict")
    for n, x, s, a, to, ef in d["rows"]:
        v = "good" if ef >= 1 else ("usable" if ef >= 0.5 else "no window")
        print(f"{n:>3}{x:>8.3f}{s:>9.4f}{a:>9.2e}{to:>8.1f}{ef:>9.2f}  {v}")


if __name__ == "__main__":
    # sanity: the confined rate at kR0 = 0.7 must match Paper 2's Table (0.328617...)
    assert abs(growth_rate(0.7, OH, RHO2, MU2, RW) - 0.3286171) < 2e-6
    # Schroeder phases must lower the peak of an equal-amplitude 16-term sine sum below the zero-phase 11.95
    th = np.linspace(0, 2 * np.pi, 8192, endpoint=False); nn = np.arange(1, 17)
    pk = np.abs(np.sin(np.outer(nn, th) + schroeder(np.ones(16))[:, None]).sum(0)).max()
    print(f"16 equal harmonics: peak {np.abs(np.sin(np.outer(nn, th)).sum(0)).max():.2f} (zero or golden-angle phases) vs {pk:.2f} (Schroeder)")
    show(design(72, range(1, 12), 1e-3, phases="zero", label="A. planned run: 11 unstable harmonics, eps = 1e-3 (stable 12-16 omitted), zero/golden phases"))
    show(design(72, range(1, 12), 1.25e-3, label="B. L = 72, 11 harmonics, eps = 0.02 dr at 16 cells, Schroeder phases"))
    show(design(72, range(4, 10), 1.25e-3, label="C. L = 72, harmonics 4-9 only, eps = 0.02 dr at 16 cells, Schroeder"))
    show(design(72, range(4, 10), 2.5e-3, label="D. as C with eps = 2.5e-3 (the amplitude demonstrated at 16 cells)"))
    show(design(36, range(2, 5), 2.5e-3, label="E. L = 36, harmonics 2-4 (kR0 0.35, 0.52, 0.70), eps = 2.5e-3"))
