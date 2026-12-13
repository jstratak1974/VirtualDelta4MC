from __future__ import annotations

from pathlib import Path
import json
import numpy as np

from .models import GridGeometry


def _sitk():
    try:
        import SimpleITK as sitk
    except ImportError as exc:
        raise RuntimeError("SimpleITK is required: pip install SimpleITK") from exc
    return sitk


def find_ct_series(directory: str | Path) -> tuple[str, list[str]]:
    sitk = _sitk()
    directory = str(directory)
    series_ids = list(sitk.ImageSeriesReader.GetGDCMSeriesIDs(directory) or [])
    if not series_ids:
        raise ValueError(f"No DICOM image series found in {directory}")
    candidates: list[tuple[int, str, list[str]]] = []
    for sid in series_ids:
        files = list(sitk.ImageSeriesReader.GetGDCMSeriesFileNames(directory, sid))
        if files:
            candidates.append((len(files), sid, files))
    candidates.sort(reverse=True)
    if not candidates:
        raise ValueError("DICOM series were listed but contained no readable files")
    _, sid, files = candidates[0]
    return sid, files


def read_ct(directory: str | Path):
    sitk = _sitk()
    sid, files = find_ct_series(directory)
    reader = sitk.ImageSeriesReader()
    reader.SetFileNames(files)
    reader.MetaDataDictionaryArrayUpdateOn()
    image = reader.Execute()
    modality = reader.GetMetaData(0, "0008|0060") if reader.HasMetaDataKey(0, "0008|0060") else ""
    if modality.upper() != "CT":
        raise ValueError(f"Largest DICOM series is {modality or 'unknown'}, not CT")
    frame_uid = reader.GetMetaData(0, "0020|0052").strip(" \0") if reader.HasMetaDataKey(0, "0020|0052") else None
    return image, frame_uid, sid


def _corners_lps(image) -> np.ndarray:
    size = image.GetSize()
    pts = []
    for x in (-0.5, size[0] - 0.5):
        for y in (-0.5, size[1] - 0.5):
            for z in (-0.5, size[2] - 0.5):
                pts.append(image.TransformContinuousIndexToPhysicalPoint((x, y, z)))
    return np.asarray(pts, dtype=float)


def resample_identity_lps(image):
    """Resample an arbitrarily oriented CT onto an identity-direction LPS grid."""
    sitk = _sitk()
    corners = _corners_lps(image)
    lo, hi = corners.min(axis=0), corners.max(axis=0)
    spacing = np.asarray(image.GetSpacing(), dtype=float)
    size = np.maximum(1, np.ceil((hi - lo) / spacing).astype(int))
    origin = lo + 0.5 * spacing
    resampler = sitk.ResampleImageFilter()
    resampler.SetInterpolator(sitk.sitkLinear)
    resampler.SetOutputPixelType(sitk.sitkFloat32)
    resampler.SetDefaultPixelValue(-1000.0)
    resampler.SetOutputSpacing(tuple(spacing))
    resampler.SetSize([int(v) for v in size])
    resampler.SetOutputOrigin(tuple(origin))
    resampler.SetOutputDirection((1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0))
    resampler.SetTransform(sitk.Transform(3, sitk.sitkIdentity))
    return resampler.Execute(image)


def prepare_ct(directory: str | Path, output_directory: str | Path, isocenter_lps_mm: tuple[float, float, float]) -> tuple[Path, GridGeometry, tuple[float, float, float]]:
    sitk = _sitk()
    out = Path(output_directory)
    out.mkdir(parents=True, exist_ok=True)
    image, frame_uid, series_uid = read_ct(directory)
    identity = resample_identity_lps(image)
    ct_path = out / "phantom_identity_lps.mhd"
    sitk.WriteImage(identity, str(ct_path), True)
    geometry = GridGeometry(
        size_xyz=tuple(int(x) for x in identity.GetSize()),
        spacing_xyz_mm=tuple(float(x) for x in identity.GetSpacing()),
        origin_lps_mm=tuple(float(x) for x in identity.GetOrigin()),
        direction=tuple(float(x) for x in identity.GetDirection()),
        frame_of_reference_uid=frame_uid,
    )
    size = np.asarray(geometry.size_xyz, dtype=float)
    spacing = np.asarray(geometry.spacing_xyz_mm, dtype=float)
    center_lps = np.asarray(geometry.origin_lps_mm) + 0.5 * (size - 1.0) * spacing
    gate_translation = tuple((center_lps - np.asarray(isocenter_lps_mm, dtype=float)).tolist())
    metadata = {
        "series_instance_uid": series_uid,
        "grid": geometry.to_dict(),
        "isocenter_lps_mm": list(isocenter_lps_mm),
        "gate_image_center_translation_mm": list(gate_translation),
        "source_ct_directory": str(Path(directory).resolve()),
    }
    (out / "ct_geometry.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    return ct_path, geometry, gate_translation

