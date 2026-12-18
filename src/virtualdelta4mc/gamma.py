from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.ndimage import map_coordinates

from .models import GridGeometry
from .resample import indices_zyx_to_lps, lps_to_indices_zyx


@dataclass
class GammaResult:
    gamma: np.ndarray
    dose_deviation_percent: np.ndarray
    distance_deviation_mm: np.ndarray
    same_point_dose_difference_percent: np.ndarray
    evaluated_mask: np.ndarray
    eligible_mask: np.ndarray
    search_limited_mask: np.ndarray
    pass_rate_percent: float
    evaluated_points: int
    mean_gamma: float
    p95_gamma: float
    criteria: dict


def _offsets(distance_mm: float, max_gamma: float, interpolation_fraction: int) -> np.ndarray:
    step = distance_mm / max(1, int(interpolation_fraction))
    radius = distance_mm * max_gamma
    n = int(math.ceil(radius / step))
    axis = np.arange(-n, n + 1, dtype=float) * step
    zz, yy, xx = np.meshgrid(axis, axis, axis, indexing="ij")
    offsets = np.column_stack((xx.ravel(), yy.ravel(), zz.ravel()))
    r = np.linalg.norm(offsets, axis=1)
    offsets = offsets[r <= radius + 1e-9]
    return offsets[np.argsort(np.linalg.norm(offsets, axis=1), kind="stable")]


def gamma_3d(
    reference_zyx: np.ndarray,
    reference_geometry: GridGeometry,
    evaluated_zyx: np.ndarray,
    evaluated_geometry: GridGeometry,
    dose_percent: float = 3.0,
    distance_mm: float = 2.0,
    threshold_percent: float = 10.0,
    local: bool = False,
    max_gamma: float = 2.0,
    interpolation_fraction: int = 5,
    batch_size: int = 5000,
) -> GammaResult:
    """Interpolated 3-D gamma with explanatory minimizing components.

    The reference grid points above threshold are tested against trilinearly
    interpolated evaluated dose at a spherical lattice around each point.
    distance_deviation_mm and dose_deviation_percent are the two components at
    the location that minimized gamma, not independent one-dimensional tests.
    """
    ref = np.asarray(reference_zyx, dtype=np.float64)
    eva = np.asarray(evaluated_zyx, dtype=np.float64)
    if ref.shape != reference_geometry.size_xyz[::-1]:
        raise ValueError("Reference array and geometry disagree")
    if eva.shape != evaluated_geometry.size_xyz[::-1]:
        raise ValueError("Evaluated array and geometry disagree")
    if not np.isfinite([dose_percent, distance_mm, max_gamma]).all() or dose_percent <= 0 or distance_mm <= 0 or max_gamma < 1:
        raise ValueError("Gamma criteria must be positive and the search radius must cover gamma = 1")
    if not 0 <= threshold_percent <= 100:
        raise ValueError("Gamma threshold must be between 0 and 100 percent")
    if interpolation_fraction < 1:
        raise ValueError("Gamma interpolation fraction must be at least one")
    norm = float(np.nanmax(ref))
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError("Reference maximum dose must be positive")
    mask = np.isfinite(ref) & (ref >= norm * threshold_percent / 100.0)
    if local:
        mask &= ref > 0
    ref_idx = np.argwhere(mask)
    gamma_map = np.full(ref.shape, np.nan, dtype=np.float32)
    dose_component = np.full(ref.shape, np.nan, dtype=np.float32)
    distance_component = np.full(ref.shape, np.nan, dtype=np.float32)
    same_point = np.full(ref.shape, np.nan, dtype=np.float32)
    offsets_lps = _offsets(distance_mm, max_gamma, interpolation_fraction)
    radii = np.linalg.norm(offsets_lps, axis=1)
    offsets_idx = lps_to_indices_zyx(offsets_lps + np.asarray(evaluated_geometry.origin_lps_mm), evaluated_geometry)
    for start in range(0, len(ref_idx), batch_size):
        idx = ref_idx[start:start + batch_size]
        points = indices_zyx_to_lps(idx, reference_geometry)
        zero_idx = lps_to_indices_zyx(points, evaluated_geometry)
        zero_values = map_coordinates(eva, zero_idx.T, order=1, mode="constant", cval=np.nan, prefilter=False)
        overlaps = np.isfinite(zero_values)
        if not overlaps.any():
            continue
        idx = idx[overlaps]
        zero_idx = zero_idx[overlaps]
        zero_values = zero_values[overlaps]
        ref_values = ref[tuple(idx.T)]
        criterion = np.maximum(ref_values * dose_percent / 100.0, 1e-12) if local else np.full_like(ref_values, norm * dose_percent / 100.0)
        same_point_dd = zero_values - ref_values
        best_g2 = (same_point_dd / criterion) ** 2
        best_dd = same_point_dd.copy()
        best_r = np.zeros(len(idx))
        active = np.arange(len(idx))
        for offset, radius in zip(offsets_idx[1:], radii[1:], strict=True):
            # Sorted radii bound the best gamma any later offset can achieve.
            spatial_g2 = (radius / distance_mm) ** 2
            active = active[best_g2[active] > spatial_g2]
            if active.size == 0:
                break
            sample_idx = zero_idx[active] + offset
            values = map_coordinates(eva, sample_idx.T, order=1, mode="constant", cval=np.nan, prefilter=False)
            dd = values - ref_values[active]
            g2 = (dd / criterion[active]) ** 2 + spatial_g2
            update = np.isfinite(g2) & (g2 < best_g2[active])
            winners = active[update]
            best_g2[winners] = g2[update]
            best_dd[winners] = dd[update]
            best_r[winners] = radius
        out_index = tuple(idx.T)
        gamma_map[out_index] = np.sqrt(best_g2).astype(np.float32)
        component_denominator = np.maximum(np.abs(ref_values), 1e-12) if local else norm
        dose_component[out_index] = (100.0 * best_dd / component_denominator).astype(np.float32)
        distance_component[out_index] = best_r.astype(np.float32)
        same_point[out_index] = (100.0 * same_point_dd / component_denominator).astype(np.float32)
    valid = np.isfinite(gamma_map) & mask
    values = gamma_map[valid]
    if len(values) == 0:
        raise ValueError("No valid overlapping dose points were available for gamma evaluation")
    passed = values <= 1.0
    return GammaResult(
        gamma=gamma_map,
        dose_deviation_percent=dose_component,
        distance_deviation_mm=distance_component,
        same_point_dose_difference_percent=same_point,
        evaluated_mask=valid,
        eligible_mask=mask,
        search_limited_mask=valid & (gamma_map > max_gamma),
        pass_rate_percent=float(100.0 * passed.mean()) if len(values) else float("nan"),
        evaluated_points=int(len(values)),
        mean_gamma=float(np.mean(values)) if len(values) else float("nan"),
        p95_gamma=float(np.percentile(values, 95)) if len(values) else float("nan"),
        criteria={
            "dose_percent": dose_percent,
            "distance_mm": distance_mm,
            "threshold_percent": threshold_percent,
            "local": local,
            "max_gamma": max_gamma,
            "interpolation_fraction": interpolation_fraction,
            "normalization_dose_gy": norm,
        },
    )

