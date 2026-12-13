import numpy as np

from virtualdelta4mc.gamma import gamma_3d
from virtualdelta4mc.models import GridGeometry


def grid(shape=(9, 9, 9), spacing=(1.0, 1.0, 1.0)):
    return GridGeometry(shape[::-1], spacing, (0.0, 0.0, 0.0))


def test_identical_dose_has_zero_gamma():
    dose = np.zeros((9, 9, 9), dtype=float)
    dose[2:7, 2:7, 2:7] = 1.0
    result = gamma_3d(dose, grid(), dose, grid(), 3, 2, 10, interpolation_fraction=1)
    assert result.pass_rate_percent == 100.0
    assert np.nanmax(result.gamma) == 0.0


def test_global_dose_difference_component():
    ref = np.ones((5, 5, 5), dtype=float)
    eva = ref * 1.02
    result = gamma_3d(ref, grid((5, 5, 5)), eva, grid((5, 5, 5)), 3, 2, 0, interpolation_fraction=1)
    assert result.pass_rate_percent == 100.0
    assert np.isclose(np.nanmedian(result.same_point_dose_difference_percent), 2.0, atol=1e-5)

