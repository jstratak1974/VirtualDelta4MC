from __future__ import annotations

import numpy as np
from scipy.ndimage import map_coordinates

from .models import GridGeometry


def indices_zyx_to_lps(indices_zyx: np.ndarray, geometry: GridGeometry) -> np.ndarray:
    idx_xyz = np.asarray(indices_zyx, dtype=float)[:, ::-1]
    scaled = idx_xyz * np.asarray(geometry.spacing_xyz_mm)
    direction = np.asarray(geometry.direction).reshape(3, 3)
    return np.asarray(geometry.origin_lps_mm) + scaled @ direction.T


def lps_to_indices_zyx(points_lps: np.ndarray, geometry: GridGeometry) -> np.ndarray:
    direction = np.asarray(geometry.direction).reshape(3, 3)
    delta = np.asarray(points_lps, dtype=float) - np.asarray(geometry.origin_lps_mm)
    idx_xyz = (delta @ np.linalg.inv(direction).T) / np.asarray(geometry.spacing_xyz_mm)
    nearest = np.rint(idx_xyz)
    idx_xyz = np.where(np.abs(idx_xyz - nearest) <= 1e-9, nearest, idx_xyz)
    return idx_xyz[:, ::-1]


def resample_array(source_zyx: np.ndarray, source_geometry: GridGeometry, target_geometry: GridGeometry, order: int = 1, cval: float = 0.0) -> np.ndarray:
    target_shape = target_geometry.size_xyz[::-1]
    output = np.empty(target_shape, dtype=np.float64)
    yy, xx = np.indices(target_shape[1:], dtype=float)
    for z in range(target_shape[0]):
        zz = np.full_like(yy, float(z))
        idx = np.column_stack((zz.ravel(), yy.ravel(), xx.ravel()))
        points = indices_zyx_to_lps(idx, target_geometry)
        source_idx = lps_to_indices_zyx(points, source_geometry)
        values = map_coordinates(np.asarray(source_zyx, dtype=float), source_idx.T, order=order, mode="constant", cval=cval, prefilter=order > 1)
        output[z] = values.reshape(target_shape[1:])
    return output

