from __future__ import annotations

from datetime import datetime
from pathlib import Path
import copy
import numpy as np

from . import __version__
from .models import GridGeometry
from .part10 import read_rt_dicom

# pydicom 3.0's dictionary predates this attribute, so use its tag.
DOSE_MEDIUM_TAG = 0x30040084


def _pydicom():
    try:
        import pydicom
    except ImportError as exc:
        raise RuntimeError("pydicom is required: pip install pydicom") from exc
    return pydicom


def load_rtdose(path: str | Path) -> tuple[np.ndarray, GridGeometry, object]:
    ds = read_rt_dicom(path, "RTDOSE")
    scaling = float(ds.DoseGridScaling)
    if not np.isfinite(scaling) or scaling <= 0:
        raise ValueError(f"Invalid RTDOSE DoseGridScaling: {scaling}")
    dose = ds.pixel_array.astype(np.float64) * scaling
    if dose.ndim == 2:
        dose = dose[np.newaxis, ...]
    iop = np.asarray(ds.ImageOrientationPatient, dtype=float)
    axis_x = iop[:3]
    axis_y = iop[3:]
    axis_z = np.cross(axis_x, axis_y)
    origin = np.asarray(ds.ImagePositionPatient, dtype=float)
    directions = np.column_stack((axis_x, axis_y, axis_z))
    if not np.allclose(directions.T @ directions, np.eye(3), atol=1e-5, rtol=0):
        raise ValueError("Invalid RTDOSE orientation")
    offsets = np.atleast_1d(np.asarray(getattr(ds, "GridFrameOffsetVector", [0.0]), dtype=float))
    if len(offsets) != dose.shape[0] or not np.isfinite(offsets).all():
        raise ValueError("RTDOSE frame offsets do not match the pixel frames")
    relative_offsets = np.isclose(offsets[0], 0, atol=1e-6)
    absolute_axial_offsets = np.allclose(iop, [1, 0, 0, 0, 1, 0]) and np.isclose(offsets[0], origin[2], atol=1e-6)
    if not (relative_offsets or absolute_axial_offsets):
        raise ValueError("Unsupported RTDOSE frame-offset convention")
    if len(offsets) > 1:
        increments = np.diff(offsets)
        if increments[0] == 0 or not np.allclose(increments, increments[0], atol=1e-5, rtol=1e-5):
            raise ValueError("RTDOSE frames must have uniform, monotonic spacing")
        dz = abs(float(increments[0]))
        if increments[0] < 0:
            directions[:, 2] *= -1
    else:
        dz = float(getattr(ds, "SliceThickness", 1.0))
    pixel_spacing = [float(v) for v in ds.PixelSpacing]
    if not np.isfinite([*pixel_spacing, dz, *origin]).all() or min(*pixel_spacing, dz) <= 0:
        raise ValueError("RTDOSE has invalid spacing or origin")
    geometry = GridGeometry(
        size_xyz=(int(ds.Columns), int(ds.Rows), int(dose.shape[0])),
        spacing_xyz_mm=(pixel_spacing[1], pixel_spacing[0], dz),
        origin_lps_mm=tuple(origin),
        direction=tuple(directions.ravel()),
        frame_of_reference_uid=str(getattr(ds, "FrameOfReferenceUID", "")) or None,
    )
    return dose, geometry, ds


def load_tps_reference_rtdose(path: str | Path) -> tuple[np.ndarray, GridGeometry, object]:
    dose, geometry, ds = load_rtdose(path)
    units = str(getattr(ds, "DoseUnits", "") or "missing")
    if units != "GY":
        raise ValueError(f"TPS reference RTDOSE must have DoseUnits=GY; found {units}.")
    return dose, geometry, ds


def validate_tps_reference_identity(ds, plan_uid: str, study_uid: str, frame_uid: str, *, patient=False) -> None:
    scope = "patient" if patient else "phantom"
    plan_label = "patient RTPLAN" if patient else "phantom verification RTPLAN"
    if ds.get("FrameOfReferenceUID") != frame_uid or ds.get("StudyInstanceUID") != study_uid:
        raise ValueError(f"The TPS RTDOSE must be in the {scope} CT study and Frame of Reference")
    references = ds.get("ReferencedRTPlanSequence", [])
    if len(references) != 1 or references[0].get("ReferencedSOPInstanceUID") != plan_uid:
        raise ValueError(f"The TPS RTDOSE must reference the selected {plan_label}")
    if ds.get("DoseSummationType") != "PLAN":
        if patient:
            raise ValueError("Patient comparison requires the TPS PLAN RTDOSE summed over the planned fractions")
        raise ValueError("Export a PLAN RTDOSE from a TPS phantom verification RTPLAN for one delivery")
    if ds.get("DoseType") != "PHYSICAL":
        raise ValueError("The TPS reference RTDOSE must contain physical dose")


def validate_patient_dose_reference(ds, structure_uid: str, fractions: int, declared_medium: str | None) -> str:
    references = ds.get("ReferencedStructureSetSequence", [])
    if references and (len(references) != 1 or references[0].get("ReferencedSOPInstanceUID") != structure_uid):
        raise ValueError("Patient TPS RTDOSE must reference the same RTSTRUCT as the selected RTPLAN")
    # Number of Fractions Included may be available in a Plan Overview item.
    for item in ds.get("PlanOverviewSequence", []):
        if item.get("NumberOfFractionsIncluded") is not None and int(item.NumberOfFractionsIncluded) != fractions:
            raise ValueError("Patient TPS RTDOSE fraction count differs from the RTPLAN")
    correction = ds.get("TissueHeterogeneityCorrection", [])
    correction = [correction] if isinstance(correction, str) else correction
    if set(correction or []) & {"ROI_OVERRIDE", "WATER"}:
        raise ValueError("Patient TPS RTDOSE uses density overrides or a homogeneous water calculation")

    encoded = ds[DOSE_MEDIUM_TAG].value if DOSE_MEDIUM_TAG in ds else ""
    if isinstance(encoded, bytes):
        encoded = encoded.decode("ascii").strip(" \x00")
    encoded = str(encoded or "").strip()
    if encoded and encoded != "DOSE_TO_MEDIUM":
        raise ValueError(f"Patient transport scores dose to medium. TPS RTDOSE declares {encoded}.")
    if declared_medium not in (None, "medium"):
        raise ValueError("Patient reference_dose_medium must be medium for this dose-to-medium calculation")
    if not encoded and declared_medium != "medium":
        raise ValueError("TPS dose medium is absent. Check the TPS calculation settings and confirm dose to medium.")
    return "DICOM Dose Deposition Calculation Medium" if encoded else "User-confirmed TPS dose to medium"


def _first_ct_dataset(ct_directory: str | Path, series_uid: str | None = None):
    pydicom = _pydicom()
    for path in sorted(Path(ct_directory).iterdir()):
        if not path.is_file():
            continue
        try:
            ds = pydicom.dcmread(str(path), stop_before_pixels=True, force=True)
            if ds.get("Modality") == "CT" and (series_uid is None or ds.get("SeriesInstanceUID") == series_uid):
                return ds
        except Exception:
            pass
    raise ValueError("No readable CT instance found for RTDOSE patient/study metadata")


def write_rtdose(
    path: str | Path,
    dose_gy_zyx: np.ndarray,
    geometry: GridGeometry,
    ct_directory: str | Path,
    rtplan_path: str | Path,
    series_description: str = "VirtualDelta4MC Geant4 dose",
    dose_units: str = "GY",
    dose_comment: str | None = None,
    ct_series_uid: str | None = None,
    dose_to_medium: bool = False,
) -> Path:
    pydicom = _pydicom()
    from pydicom.dataset import FileDataset, FileMetaDataset
    from pydicom.sequence import Sequence
    from pydicom.uid import ExplicitVRLittleEndian, RTDoseStorage, generate_uid

    dose = np.asarray(dose_gy_zyx, dtype=np.float64)
    if dose.shape != (geometry.size_xyz[2], geometry.size_xyz[1], geometry.size_xyz[0]):
        raise ValueError(f"Dose shape {dose.shape} does not match grid {geometry.size_xyz[::-1]}")
    if not np.all(np.isfinite(dose)) or np.min(dose) < 0:
        raise ValueError("RTDOSE must contain finite, non-negative values")
    ct = _first_ct_dataset(ct_directory, ct_series_uid)
    plan = pydicom.dcmread(str(rtplan_path), stop_before_pixels=True)
    expected_frame = geometry.frame_of_reference_uid or ct.get("FrameOfReferenceUID")
    if (plan.get("StudyInstanceUID") != ct.get("StudyInstanceUID") or
            plan.get("FrameOfReferenceUID") != expected_frame or ct.get("FrameOfReferenceUID") != expected_frame):
        raise ValueError("Output RTDOSE requires a reference RTPLAN in the CT Study and Frame of Reference")
    sop_uid = generate_uid()
    file_meta = FileMetaDataset()
    file_meta.MediaStorageSOPClassUID = RTDoseStorage
    file_meta.MediaStorageSOPInstanceUID = sop_uid
    file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
    file_meta.ImplementationClassUID = generate_uid()
    ds = FileDataset(str(path), {}, file_meta=file_meta, preamble=b"\0" * 128)
    for name in ("PatientName", "PatientID", "PatientBirthDate", "PatientSex", "StudyInstanceUID", "StudyID",
                 "StudyDate", "StudyTime", "ReferringPhysicianName", "AccessionNumber"):
        if hasattr(ct, name):
            setattr(ds, name, copy.deepcopy(getattr(ct, name)))
    now = datetime.now()
    ds.SpecificCharacterSet = getattr(ct, "SpecificCharacterSet", "ISO_IR 100")
    ds.SOPClassUID = RTDoseStorage
    ds.SOPInstanceUID = sop_uid
    ds.SeriesInstanceUID = generate_uid()
    ds.Modality = "RTDOSE"
    ds.SeriesNumber = 9001
    ds.InstanceNumber = 1
    ds.SeriesDescription = series_description
    ds.ContentDate = now.strftime("%Y%m%d")
    ds.ContentTime = now.strftime("%H%M%S.%f")
    ds.Manufacturer = "VirtualDelta4MC"
    ds.ManufacturerModelName = "OpenGATE-Geant4 secondary calculation"
    ds.SoftwareVersions = __version__
    ds.FrameOfReferenceUID = geometry.frame_of_reference_uid or getattr(ct, "FrameOfReferenceUID", generate_uid())
    ds.PositionReferenceIndicator = getattr(ct, "PositionReferenceIndicator", "")
    direction = np.asarray(geometry.direction, dtype=float).reshape(3, 3)
    axis_x, axis_y, axis_z = direction[:, 0], direction[:, 1], direction[:, 2]
    ds.ImagePositionPatient = [f"{v:.8f}" for v in geometry.origin_lps_mm]
    ds.ImageOrientationPatient = [f"{v:.10f}" for v in np.r_[axis_x, axis_y]]
    ds.PixelSpacing = [f"{geometry.spacing_xyz_mm[1]:.8f}", f"{geometry.spacing_xyz_mm[0]:.8f}"]
    ds.SliceThickness = f"{geometry.spacing_xyz_mm[2]:.8f}"
    ds.Rows = geometry.size_xyz[1]
    ds.Columns = geometry.size_xyz[0]
    ds.NumberOfFrames = geometry.size_xyz[2]
    offset_sign = -1 if np.dot(np.cross(axis_x, axis_y), axis_z) < 0 else 1
    ds.GridFrameOffsetVector = [f"{i * geometry.spacing_xyz_mm[2] * offset_sign:.8f}" for i in range(geometry.size_xyz[2])]
    ds.FrameIncrementPointer = [0x3004000C]
    ds.SamplesPerPixel = 1
    ds.PhotometricInterpretation = "MONOCHROME2"
    ds.BitsAllocated = 32
    ds.BitsStored = 32
    ds.HighBit = 31
    ds.PixelRepresentation = 0
    if dose_units not in {"GY", "RELATIVE"}:
        raise ValueError("DICOM DoseUnits must be GY or RELATIVE")
    ds.DoseUnits = dose_units
    if dose_comment is not None:
        ds.DoseComment = dose_comment
    ds.DoseType = "PHYSICAL"
    ds.DoseSummationType = "PLAN"
    ds.TissueHeterogeneityCorrection = "IMAGE"
    if dose_to_medium:
        ds.add_new(DOSE_MEDIUM_TAG, "CS", "DOSE_TO_MEDIUM")
    max_dose = float(np.max(dose))
    scaling = max_dose / (2**32 - 1) if max_dose > 0 else 1.0
    scaling = max(scaling, float(np.finfo(np.float64).tiny))
    pixels = np.rint(dose / scaling).clip(0, 2**32 - 1).astype("<u4")
    # DICOM DS is limited to 16 characters; 10 significant digits is ample
    # relative to the 32-bit integer dose encoding.
    ds.DoseGridScaling = f"{scaling:.10g}"
    ds.PixelData = pixels.tobytes(order="C")
    ref = pydicom.dataset.Dataset()
    ref.ReferencedSOPClassUID = plan.SOPClassUID
    ref.ReferencedSOPInstanceUID = plan.SOPInstanceUID
    ds.ReferencedRTPlanSequence = Sequence([ref])
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ds.save_as(str(path), enforce_file_format=True)
    return path

