"""Correction of the frozen cells of a level-set twin difference, shared by the Python analysis (the Fortran one is fill_frozen in src/interface_mode_mod.f90)."""
import numpy as np


def fill_frozen(X):
    """Give the exactly zero band cells of a level-set difference X[z, r, t] the mean of the nonzero cells of the same station. While the displacement is below about 0.01 cell the solver leaves the level set on one side of the interface unchanged (volume-fraction cut-off VOFTOL_SLOPES), so these zeros are not data."""
    live = X != 0
    n = live.sum(axis=1, keepdims=True)
    return np.where(live, X, X.sum(axis=1, keepdims=True) / np.maximum(n, 1))


if __name__ == "__main__":
    x = np.array([[[0.0], [0.0], [2.0], [4.0]], [[1.0], [2.0], [3.0], [4.0]], [[0.0], [0.0], [0.0], [0.0]]])
    y = fill_frozen(x)[:, :, 0]
    assert (y == [[3, 3, 2, 4], [1, 2, 3, 4], [0, 0, 0, 0]]).all()
    print("frozen.py: passed")
