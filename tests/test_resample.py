import numpy as np

from virtualdelta4mc.models import GridGeometry
from virtualdelta4mc.resample import indices_zyx_to_lps, lps_to_indices_zyx, resample_array


def test_coordinate_round_trip():
    g = GridGeometry((4, 5, 6), (1.2, 2.3, 3.4), (-10, 20, 30))
    idx = np.array([[0, 0, 0], [5, 4, 3], [2.5, 1.2, 0.7]])
    assert np.allclose(lps_to_indices_zyx(indices_zyx_to_lps(idx, g), g), idx)


def test_identity_resample():
    g = GridGeometry((4, 5, 6), (1, 1, 1), (0, 0, 0))
    a = np.arange(6 * 5 * 4, dtype=float).reshape(6, 5, 4)
    assert np.allclose(resample_array(a, g, g), a)

