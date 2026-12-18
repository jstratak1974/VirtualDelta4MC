"""Read and prepare RT Plan and RT Dose files for DICOM Part 10 interchange."""

from __future__ import annotations

from filecmp import cmp
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import BinaryIO

from pydicom import dcmread
from pydicom.dataset import FileDataset
from pydicom.errors import InvalidDicomError
from pydicom.filebase import DicomBytesIO
from pydicom.filereader import read_dataset
from pydicom.filewriter import write_file_meta_info
from pydicom.uid import (
    ExplicitVRBigEndian,
    ExplicitVRLittleEndian,
    ImplicitVRLittleEndian,
    RTDoseStorage,
    RTPlanStorage,
    UID,
)


RT_STORAGE_CLASSES = {"RTPLAN": RTPlanStorage, "RTDOSE": RTDoseStorage}
NATIVE_SYNTAXES = {
    (True, True): ImplicitVRLittleEndian,
    (False, True): ExplicitVRLittleEndian,
    (False, False): ExplicitVRBigEndian,
}
REQUIRED_META = (
    "FileMetaInformationGroupLength",
    "FileMetaInformationVersion",
    "MediaStorageSOPClassUID",
    "MediaStorageSOPInstanceUID",
    "TransferSyntaxUID",
    "ImplementationClassUID",
)


def _read_rt_object(path: Path, expected_modality: str | None, *,
                    stop_before_pixels: bool) -> tuple[FileDataset, bool]:
    try:
        try:
            dataset = dcmread(path, stop_before_pixels=stop_before_pixels, defer_size="1 MB")
        except InvalidDicomError:
            dataset = dcmread(path, force=True, stop_before_pixels=stop_before_pixels, defer_size="1 MB")
    except OSError:
        raise
    except Exception as exc:
        raise ValueError(f"Could not decode DICOM file {path}. Export it again from the TPS.") from exc

    modality = str(dataset.get("Modality", ""))
    sop_class = RT_STORAGE_CLASSES.get(modality)
    if sop_class is None or dataset.get("SOPClassUID") != sop_class:
        raise ValueError(f"{path}: expected RT Plan Storage or RT Dose Storage, found {modality or 'unknown modality'}.")
    if expected_modality is not None and modality != expected_modality:
        raise ValueError(f"{path}: expected {expected_modality}, found {modality}.")
    instance = dataset.get("SOPInstanceUID")
    if not instance or not UID(str(instance)).is_valid:
        raise ValueError(f"{path}: missing or invalid SOP Instance UID.")

    meta = dataset.file_meta
    complete = dataset.preamble is not None and all(meta.get(key) for key in REQUIRED_META)
    for key, value in (("MediaStorageSOPClassUID", sop_class), ("MediaStorageSOPInstanceUID", instance)):
        if meta.get(key) and meta[key].value != value:
            raise ValueError(f"{path}: {key} conflicts with the dataset.")
        setattr(meta, key, value)

    syntax = meta.get("TransferSyntaxUID")
    if not syntax:
        pixel_data = dataset.get_item(0x7FE00010, keep_deferred=True)
        if getattr(pixel_data, "length", None) == 0xFFFFFFFF or getattr(pixel_data, "is_undefined_length", False):
            raise ValueError(f"{path}: encapsulated Pixel Data needs a declared Transfer Syntax UID.")
        syntax = NATIVE_SYNTAXES.get(dataset.original_encoding)
    if syntax is None or not UID(str(syntax)).is_transfer_syntax:
        raise ValueError(f"{path}: unsupported Transfer Syntax. Export a Part 10 file from the TPS.")
    meta.TransferSyntaxUID = syntax
    return dataset, complete


def read_rt_dicom(path: str | Path, expected_modality: str, *, stop_before_pixels: bool = False) -> FileDataset:
    """Read a supported RT object, recovering its file metadata in memory if needed."""
    dataset, _ = _read_rt_object(Path(path), expected_modality, stop_before_pixels=stop_before_pixels)
    return dataset


def _seek_to_dataset(source: BinaryIO, has_preamble: bool) -> None:
    # Part 10 file meta elements are group 0002 and explicit VR little endian.
    source.seek(132 if has_preamble else 0)
    offset = source.tell()
    if source.read(2) == b"\x02\x00":
        source.seek(offset)
        read_dataset(source, False, True, stop_when=lambda tag, vr, length: tag.group != 2)
        offset = source.tell()
    source.seek(offset)
    group = source.read(2)
    if len(group) < 2 or group == b"\x00\x00":
        raise ValueError("Expected a DICOM dataset after the file metadata. Export it again from the TPS.")
    source.seek(offset)


def normalize_part10(path: str | Path, output_directory: str | Path,
                     expected_modality: str | None = None) -> Path:
    """Return a Part 10 input path, writing a verified copy only when required."""
    source_path = Path(path).resolve()
    dataset, complete = _read_rt_object(source_path, expected_modality, stop_before_pixels=False)
    if complete:
        return source_path

    header = DicomBytesIO()
    header.is_little_endian = True
    header.is_implicit_VR = False
    header.write(dataset.preamble or bytes(128))
    header.write(b"DICM")
    for key in ("FileMetaInformationVersion", "ImplementationClassUID"):
        if key in dataset.file_meta and not dataset.file_meta.get(key):
            delattr(dataset.file_meta, key)
    write_file_meta_info(header, dataset.file_meta, enforce_standard=True)
    prefix = header.getvalue()
    digest = sha256(prefix)

    folder = Path(output_directory).resolve()
    folder.mkdir(parents=True, exist_ok=True)
    file = NamedTemporaryFile(dir=folder, suffix=".dcm", delete=False)
    temporary = Path(file.name)
    try:
        with file:
            file.write(prefix)
            with source_path.open("rb") as source:
                _seek_to_dataset(source, dataset.preamble is not None)
                while block := source.read(1024 * 1024):
                    file.write(block)
                    digest.update(block)
        verified, verified_complete = _read_rt_object(temporary, dataset.Modality, stop_before_pixels=True)
        if not verified_complete or verified.SOPInstanceUID != dataset.SOPInstanceUID:
            raise ValueError(f"Could not verify the Part 10 copy of {source_path}.")

        # The digest distinguishes exports with the same filename.
        stem = source_path.stem.encode("utf-8", errors="replace")[:144].decode("utf-8", errors="ignore")
        destination = folder / f"{stem}_{digest.hexdigest()[:16]}_Part10.dcm"
        if destination.exists():
            if not cmp(temporary, destination, shallow=False):
                raise FileExistsError(f"A different file already exists at {destination}.")
        else:
            temporary.replace(destination)
        return destination
    finally:
        temporary.unlink(missing_ok=True)
