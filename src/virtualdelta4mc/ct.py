from __future__ import annotations

from pathlib import Path
import json
import numpy as np

from .models import GridGeometry
from .ct_calibration import scanner_attributes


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


def read_patient_ct(directory: str | Path, structure, study_uid: str, frame_uid: str):
    """Read the referenced planning CT on its native regular LPS lattice."""
    from pydicom import dcmread
    from pydicom.errors import InvalidDicomError
    from pydicom.uid import CTImageStorage

    references: dict[str, set[str]] = {}
    for frame in structure.get("ReferencedFrameOfReferenceSequence", []):
        if frame.get("FrameOfReferenceUID") != frame_uid:
            continue
        for study in frame.get("RTReferencedStudySequence", []):
            for series in study.get("RTReferencedSeriesSequence", []):
                uid = series.get("SeriesInstanceUID")
                if uid:
                    references.setdefault(str(uid), set()).update(
                        str(item.ReferencedSOPInstanceUID) for item in series.get("ContourImageSequence", [])
                    )

    series_files: dict[str, list] = {}
    for path in sorted(Path(directory).iterdir()):
        if not path.is_file():
            continue
        try:
            ds = dcmread(path, stop_before_pixels=True)
        except InvalidDicomError:
            continue
        uid = ds.get("SeriesInstanceUID")
        if ds.get("Modality") == "CT" and uid in references:
            series_files.setdefault(str(uid), []).append((path, ds))
    if len(series_files) != 1:
        raise ValueError("Provide a folder with exactly one CT series referenced by the RTSTRUCT in the plan Frame of Reference")

    series_uid, slices = next(iter(series_files.items()))
    if len(slices) < 2:
        raise ValueError("Patient CT must contain at least two conventional single-frame CT slices")
    first = slices[0][1]
    orientation = np.asarray(first.get("ImageOrientationPatient", []), dtype=float)
    if orientation.shape != (6,) or not np.isfinite(orientation).all():
        raise ValueError("Patient CT is missing valid ImageOrientationPatient")
    axes = orientation.reshape(2, 3)
    if not np.allclose(axes @ axes.T, np.eye(2), rtol=0, atol=1e-5):
        raise ValueError("Patient CT ImageOrientationPatient is not orthonormal")
    x = axes[0] / np.linalg.norm(axes[0])
    normal = np.cross(x, axes[1])
    normal /= np.linalg.norm(normal)
    direction = np.column_stack((x, np.cross(normal, x), normal))
    pixel_spacing = np.asarray(first.get("PixelSpacing", []), dtype=float)
    if pixel_spacing.shape != (2,) or not np.isfinite(pixel_spacing).all() or np.any(pixel_spacing <= 0):
        raise ValueError("Patient CT has invalid PixelSpacing")
    shape = (int(first.Rows), int(first.Columns))
    scanner = scanner_attributes(first)
    positions = []
    sop_instances = set()
    for _, ds in slices:
        sop_uid = ds.get("SOPInstanceUID")
        if (ds.get("SOPClassUID") != CTImageStorage or int(ds.get("NumberOfFrames", 1)) != 1 or
                not sop_uid or sop_uid in sop_instances):
            raise ValueError("Patient CT requires unique, conventional single-frame CT Image Storage instances")
        if ds.get("StudyInstanceUID") != study_uid or ds.get("FrameOfReferenceUID") != frame_uid:
            raise ValueError("All patient CT slices must share the RTPLAN Study and Frame of Reference")
        if ds.get("PatientID") != first.get("PatientID"):
            raise ValueError("Patient CT contains inconsistent PatientID values")
        if ds.get("PatientPosition") != "HFS" or str(ds.get("AnatomicalOrientationType") or "BIPED") != "BIPED":
            raise ValueError("Patient CT transport requires head-first supine (HFS) human geometry")
        if ("LOCALIZER" in (ds.get("ImageType") or []) or ds.get("MultiEnergyCTAcquisition") == "YES" or
                str(ds.get("RescaleType") or "HU").strip().upper() != "HU" or ds.get("ModalityLUTSequence")):
            raise ValueError("Use conventional planning CT images whose linear rescale yields Hounsfield Units")
        spacing = np.asarray(ds.get("PixelSpacing", []), dtype=float)
        iop = np.asarray(ds.get("ImageOrientationPatient", []), dtype=float)
        position = np.asarray(ds.get("ImagePositionPatient", []), dtype=float)
        if (spacing.shape != (2,) or iop.shape != (6,) or position.shape != (3,) or
                (int(ds.Rows), int(ds.Columns)) != shape or
                not np.allclose(spacing, pixel_spacing, rtol=0, atol=1e-5) or
                not np.allclose(iop, orientation, rtol=0, atol=1e-5) or not np.isfinite(position).all()):
            raise ValueError("The patient CT slices must have matching orientation, pixel spacing and matrix size")
        if scanner_attributes(ds) != scanner:
            raise ValueError("Patient CT contains mixed scanner or reconstruction metadata")
        sop_instances.add(sop_uid)
        positions.append(position)
    if not references[series_uid] <= sop_instances:
        raise ValueError("The patient CT folder is missing one or more slices referenced by the RTSTRUCT")

    positions = np.asarray(positions)
    order = np.argsort(positions @ normal)
    origin = positions[order[0]]
    ordered_positions = positions[order]
    dz = float(np.dot(ordered_positions[-1] - origin, normal) / (len(slices) - 1))
    expected = origin + np.outer(np.arange(len(slices)) * dz, normal)
    if (dz <= 0 or np.any(np.diff(ordered_positions @ normal) <= 0) or
            not np.allclose(ordered_positions, expected, rtol=0, atol=0.02)):
        raise ValueError("Patient CT slices are duplicated, irregularly spaced, or shifted in plane")

    hu = np.empty((len(slices), *shape), dtype=np.float32)
    for z, index in enumerate(order):
        path, header = slices[index]
        try:
            stored = dcmread(path).pixel_array
        except (ValueError, RuntimeError, NotImplementedError, AttributeError) as exc:
            raise ValueError(f"Cannot decode CT pixels in {path.name}. Check the DICOM codec or export uncompressed CT.") from exc
        slope = float(header.get("RescaleSlope", np.nan))
        intercept = float(header.get("RescaleIntercept", np.nan))
        if stored.shape != shape or not np.isfinite([slope, intercept]).all() or slope <= 0:
            raise ValueError("Patient CT requires valid pixel dimensions, positive RescaleSlope and finite RescaleIntercept")
        hu[z] = stored.astype(np.float64) * slope + intercept
        if not np.isfinite(hu[z]).all():
            raise ValueError("Patient CT rescaling produced nonfinite HU")
        padding = header.get("PixelPaddingValue")
        if padding is not None:
            lo, hi = sorted((int(padding), int(header.get("PixelPaddingRangeLimit", padding))))
            hu[z][(stored >= lo) & (stored <= hi)] = np.nan

    image = _sitk().GetImageFromArray(hu)
    image.SetSpacing((float(pixel_spacing[1]), float(pixel_spacing[0]), dz))
    image.SetOrigin(tuple(origin))
    image.SetDirection(tuple(direction.ravel()))
    return image, slices[order[0]][1]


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
    image, frame_uid, series_uid = read_ct(directory)
    return write_prepared_ct(
        resample_identity_lps(image), directory, output_directory, isocenter_lps_mm,
        frame_uid, series_uid, "phantom_identity_lps.mhd",
    )


def write_prepared_ct(
    image, directory, output_directory, isocenter_lps_mm, frame_uid, series_uid, filename,
) -> tuple[Path, GridGeometry, tuple[float, float, float]]:
    out = Path(output_directory)
    out.mkdir(parents=True, exist_ok=True)
    ct_path = out / filename
    _sitk().WriteImage(image, str(ct_path), True)
    geometry = GridGeometry(
        size_xyz=tuple(int(x) for x in image.GetSize()),
        spacing_xyz_mm=tuple(float(x) for x in image.GetSpacing()),
        origin_lps_mm=tuple(float(x) for x in image.GetOrigin()),
        direction=tuple(float(x) for x in image.GetDirection()),
        frame_of_reference_uid=frame_uid,
    )
    center_index = tuple((n - 1) / 2 for n in geometry.size_xyz)
    center_lps = np.asarray(image.TransformContinuousIndexToPhysicalPoint(center_index))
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

