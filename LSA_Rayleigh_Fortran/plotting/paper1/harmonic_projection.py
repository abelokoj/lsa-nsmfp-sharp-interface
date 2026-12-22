#!/usr/bin/env python3
"""Decomposition of the band level set after projection on the imposed axial wavelength (Paper 1, origin of the bias of the level-set rate).

The band |r - 1| < 2 dr of the twin difference is projected on exp(i k z), k = 2 pi / (domain length), which removes the mean and the higher harmonics, and
decomposed at ranks 1 to 4 over the window of the interface fit. Prints one line per run: label, the four rates, snapshots.

    python3 plotting/paper1/harmonic_projection.py runs/analysis sw040_16 sw050_16 ...      (needs <run>/export_ls and records/<run>.csv)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from frozen import fill_frozen  # noqa: E402


def rate(C, dt, r):
    """Growth rate of the strongest growing, nearly real mode of the snapshots C at rank r."""
    A, B = C[:, :-1], C[:, 1:]
    U, s, V = np.linalg.svd(A, full_matrices=False)
    r = min(r, int(np.sum(s > 1e-12 * s[0])))
    U, s, V = U[:, :r], s[:r], V[:r]
    mu, W = np.linalg.eig(U.conj().T @ B @ V.conj().T / s)
    Phi = B @ V.conj().T / s @ W
    b = np.abs(np.linalg.lstsq(Phi, C[:, 0], rcond=None)[0]) * np.linalg.norm(Phi, axis=0)
    om = np.log(mu.astype(complex)) / dt
    ok = (om.real > 0) & (np.abs(om.imag) <= 0.1 * om.real)
    return om[np.argmax(np.where(ok, b, -1))].real if ok.any() else np.nan


def projected(X, r, z, length):
    """X(z, r, t) in the band, projected on the first harmonic and weighted by the cell volume."""
    X = fill_frozen(np.array(X))
    return np.tensordot(np.exp(-2j * np.pi * z / length), X, axes=(0, 0)) * (2.0 / len(z)) * np.sqrt(r)[:, None]


def run(analysis, label):
    d = os.path.join(analysis, label, "export_ls")
    with open(os.path.join(d, "perturbation.txt")) as fh:
        info = {k.strip(): v for k, v in (x.split("=", 1) for x in fh if "=" in x)}
    nx, ny = (int(v) for v in info["grid_nx_ny_ncomp"].split()[:2])
    rmax, length = (float(v) for v in info["domain_lo_r_lo_z_hi_r_hi_z"].split()[2:])
    t = np.loadtxt(os.path.join(d, "times.txt"), ndmin=1)
    with open(os.path.join(analysis, "records", label + ".csv")) as fh:
        lo, hi = (float(v) for v in fh.readlines()[1].split(",")[2:4])
    r = (np.arange(nx) + 0.5) * rmax / nx
    band, win = np.abs(r - 1.0) < 2.0 * rmax / nx, (t >= lo - 1e-6) & (t <= hi + 1e-6)
    X = np.fromfile(os.path.join(d, "perturbation.bin"), "<f8").reshape((nx * ny, len(t)), order="F").reshape(ny, nx, len(t))
    C = projected(X[:, band][:, :, win], r[band], (np.arange(ny) + 0.5) * length / ny, length)
    dt = (t[win][-1] - t[win][0]) / (win.sum() - 1)
    return [rate(C, dt, k) for k in (1, 2, 3, 4)], int(win.sum())


def self_check():
    """A growing first harmonic with a second harmonic and a mean that grow twice as fast: the projection returns the rate of the first."""
    r, n, s, L = np.array([0.906, 0.969, 1.031, 1.094]), 144, 0.33, 9.0
    z, t = (np.arange(n) + 0.5) * L / n, np.arange(50) * 0.08
    a = 0.02 * np.exp(s * t)
    X = (a * np.sin(2 * np.pi * z / L)[:, None] - a**2 * (0.5 + np.cos(4 * np.pi * z / L))[:, None])[:, None, :] * np.ones((1, 4, 1))
    assert abs(rate(projected(X, r, z, L), 0.08, 1) / s - 1) < 1e-10


if __name__ == "__main__":
    self_check()
    for lab in sys.argv[2:]:
        g, m = run(sys.argv[1], lab)
        print(f"{lab} rank 1 to 4: " + " ".join(f"{v:.6f}" for v in g) + f"  snapshots {m}", flush=True)
