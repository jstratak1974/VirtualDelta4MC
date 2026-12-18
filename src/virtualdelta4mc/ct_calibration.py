"""Scanner-specific HU calibration and voxel material bins for patient CT."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
import math
from pathlib import Path

import numpy as np
import yaml


_SCANNER_FIELDS = ("Manufacturer", "ManufacturerModelName", "DeviceSerialNumber", "KVP", "ConvolutionKernel")
_MAX_MATERIAL_LABEL = np.iinfo(np.uint16).max


def scanner_attributes(dataset) -> dict[str, str]:
    return {name: str(dataset.get(name, "")).strip() for name in _SCANNER_FIELDS}


@dataclass
class CTCalibration:
    calibration_id: str
    quantity: str
    points: np.ndarray
    tissue_starts: np.ndarray
    base_materials: list[str]
    max_bin_width: float
    synthetic_example: bool
    scanner_match: dict[str, str]
    source_sha256: dict[str, str]

    def check_scanner(self, attributes: dict[str, str]) -> None:
        for field, expected in self.scanner_match.items():
            observed = attributes.get(field, "")
            matches = observed.casefold() == expected.casefold()
            if field == "KVP" and observed:
                try:
                    matches = math.isclose(float(observed), float(expected), abs_tol=0.01)
                except ValueError:
                    matches = False
            if not matches:
                raise ValueError(f"CT calibration {field} mismatch: CT {observed or '(missing)'}, calibration {expected}")


def load_ct_calibration(path: str | Path) -> CTCalibration:
    path = Path(path)
    source = path.read_bytes()
    value = yaml.safe_load(source)
    if not isinstance(value, dict):
        raise ValueError("CT calibration YAML must contain a mapping")
    calibration_id = value.get("calibration_id")
    if not isinstance(calibration_id, str) or not calibration_id.strip():
        raise ValueError("Give the CT calibration a calibration_id")
    quantity = value.get("curve_quantity")
    if quantity not in ("red", "mass_density_g_cm3"):
        raise ValueError("CT curve_quantity must be red (relative to water) or mass_density_g_cm3")
    if ("curve" in value) == ("curve_csv" in value):
        raise ValueError("Specify exactly one of curve or curve_csv in the CT calibration")
    hashes = {"calibration_yaml": sha256(source).hexdigest()}
    if "curve_csv" in value:
        csv_path = path.parent / str(value["curve_csv"])
        csv_source = csv_path.read_bytes()
        hashes["curve_csv"] = sha256(csv_source).hexdigest()
        reader = csv.reader(StringIO(csv_source.decode("utf-8-sig"), newline=""))
        if next(reader, None) != ["hu", quantity]:
            raise ValueError(f"CT curve CSV must start with hu,{quantity}")
        pairs = list(reader)
    else:
        pairs = value["curve"]
    try:
        points = np.asarray(pairs, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError("CT curve must contain numeric [HU, value] pairs") from exc
    if (points.ndim != 2 or points.shape[1] != 2 or len(points) < 2 or
            not np.isfinite(points).all() or np.any(np.diff(points[:, 0]) <= 0) or
            np.any(points[:, 1] < 0) or np.any(np.diff(points[:, 1]) < 0)):
        raise ValueError("CT curve requires strictly increasing HU and finite, nondecreasing nonnegative values")

    tissues = value.get("tissues")
    if not isinstance(tissues, list) or not tissues:
        raise ValueError("Supply the tissue composition intervals as tissues: [[minimum HU, G4_material], ...]")
    if any(not isinstance(row, list) or len(row) != 2 or not isinstance(row[1], str)
           or not row[1].startswith("G4_") for row in tissues):
        raise ValueError("Each tissue entry needs a lower HU bound and a Geant4 NIST material name")
    tissue_starts = np.array([float(row[0]) for row in tissues])
    if (not np.isfinite(tissue_starts).all() or tissue_starts[0] != points[0, 0] or
            np.any(np.diff(tissue_starts) <= 0) or tissue_starts[-1] >= points[-1, 0]):
        raise ValueError("Tissue lower bounds must start at the first calibration HU and increase within the curve")
    if any(material != "G4_AIR" and np.interp(lower, *points.T) <= 0
           for lower, (_, material) in zip(tissue_starts, tissues, strict=True)):
        raise ValueError("Zero calibration values are supported only in the G4_AIR interval")
    max_width = float(value.get("max_bin_width", 0.02))
    if not math.isfinite(max_width) or max_width <= 0:
        raise ValueError("CT max_bin_width must be finite and positive in the curve quantity's units")
    example = value.get("synthetic_example", False)
    if not isinstance(example, bool):
        raise ValueError("synthetic_example must be true or false")
    scanner_match = value.get("scanner_match", {})
    if (not isinstance(scanner_match, dict) or set(scanner_match) - set(_SCANNER_FIELDS)
            or any(not isinstance(item, (str, int, float)) or not str(item).strip() for item in scanner_match.values())):
        raise ValueError(f"scanner_match accepts nonempty values for {', '.join(_SCANNER_FIELDS)}")
    return CTCalibration(
        calibration_id.strip(), quantity, points, tissue_starts, [row[1] for row in tissues],
        max_width, example, {key: str(item).strip() for key, item in scanner_match.items()}, hashes,
    )


def map_ct_materials(hu_zyx: np.ndarray, calibration: CTCalibration) -> tuple[np.ndarray, dict]:
    """Interpolate the curve and assign midpoint values without spanning a tissue boundary."""
    curve = calibration.points
    nodes = np.union1d(curve[:, 0], calibration.tissue_starts)
    values = np.interp(nodes, *curve.T)
    with np.errstate(over="ignore"):
        subdivision_counts = np.maximum(1, np.ceil(np.diff(values) / calibration.max_bin_width))
    if subdivision_counts.sum() > _MAX_MATERIAL_LABEL:
        raise ValueError("CT calibration needs more than 65535 material bins. Increase max_bin_width.")
    counts = subdivision_counts.astype(int)
    edges = np.concatenate([
        np.linspace(lo, hi, count, endpoint=False)
        for lo, hi, count in zip(nodes[:-1], nodes[1:], counts, strict=True)
    ] + [nodes[-1:]])
    if np.any(np.diff(edges) <= 0):
        raise ValueError("CT calibration bin boundaries are indistinguishable. Increase max_bin_width.")
    midpoints = edges[:-1] + 0.5 * np.diff(edges)
    bin_values = np.interp(midpoints, *curve.T)
    tissue_indices = np.searchsorted(calibration.tissue_starts, midpoints, side="right") - 1
    labels = np.zeros(hu_zyx.shape, dtype=np.uint16)
    voxel_counts = np.zeros(len(edges), dtype=np.int64)
    observed_min, observed_max, out_of_range = np.inf, -np.inf, 0
    for hu, label_slice in zip(hu_zyx, labels, strict=True):
        valid = ~np.isnan(hu)
        samples = hu[valid]
        if samples.size:
            observed_min = min(observed_min, float(samples.min()))
            observed_max = max(observed_max, float(samples.max()))
            out_of_range += np.count_nonzero((samples < edges[0]) | (samples > edges[-1]))
        # Intervals are left closed. The final calibrated HU is included.
        label_slice[valid] = np.searchsorted(edges[1:-1], samples, side="right") + 1
        voxel_counts += np.bincount(label_slice.ravel(), minlength=len(edges))
    if out_of_range:
        raise ValueError(
            f"{out_of_range:,} patient voxels fall outside the calibrated HU range "
            f"[{edges[0]:g}, {edges[-1]:g}]. Observed range [{observed_min:g}, {observed_max:g}]. "
            "Use the appropriate scanner calibration or review the CT export."
        )
    if not np.any(voxel_counts[1:]):
        raise ValueError("Patient CT contains only pixel padding")
    bins = [
        {
            "label": int(label),
            "name": f"VD4_CT_{label:05d}",
            "hu_min": float(edges[label - 1]),
            "hu_max": float(edges[label]),
            "base_material": calibration.base_materials[tissue_indices[label - 1]],
            "curve_value": float(bin_values[label - 1]),
            "voxel_count": int(voxel_counts[label]),
        }
        for label in np.flatnonzero(voxel_counts[1:]) + 1
    ]
    audit = {
        "calibration_id": calibration.calibration_id,
        "curve_quantity": calibration.quantity,
        "curve": curve.tolist(),
        "tissues": list(zip(calibration.tissue_starts.tolist(), calibration.base_materials, strict=True)),
        "source_sha256": calibration.source_sha256,
        "scanner_match": calibration.scanner_match,
        "synthetic_example": calibration.synthetic_example,
        "max_bin_width": calibration.max_bin_width,
        "observed_hu_range": [observed_min, observed_max],
        "pixel_padding_voxels": int(voxel_counts[0]),
        "pixel_padding_material": "G4_AIR",
        "used_material_bins": bins,
    }
    return labels, audit
