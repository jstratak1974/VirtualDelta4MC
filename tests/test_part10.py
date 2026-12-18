"""Part 10 preparation of synthetic RT objects and pipeline input checks."""

import json
from pathlib import Path

import numpy as np
import pytest
from pydicom import dcmread, dcmwrite
from pydicom.encaps import encapsulate
from pydicom.errors import InvalidDicomError
from pydicom.uid import ExplicitVRBigEndian, ExplicitVRLittleEndian, ImplicitVRLittleEndian, RLELossless

from test_phantom_job import make_case
from virtualdelta4mc.cli import main
from virtualdelta4mc.dicom_dose import write_rtdose
from virtualdelta4mc.job import prepare_job, validate_job
from virtualdelta4mc.models import GridGeometry
from virtualdelta4mc.part10 import normalize_part10


def dataset_bytes(path):
    path = Path(path)
    meta = dcmread(path, stop_before_pixels=True).file_meta
    return path.read_bytes()[144 + meta.FileMetaInformationGroupLength:]


def reference_dose(config, path):
    plan = dcmread(config.rtplan_path, stop_before_pixels=True)
    grid = GridGeometry((2, 2, 2), (5, 5, 5), (0, 0, 0), frame_of_reference_uid=plan.FrameOfReferenceUID)
    return write_rtdose(path, np.ones((2, 2, 2)), grid, config.ct_directory, config.rtplan_path)


@pytest.mark.parametrize("syntax", [ImplicitVRLittleEndian, ExplicitVRLittleEndian, ExplicitVRBigEndian])
def test_wrap_preserves_dataset_and_encoding(tmp_path, syntax):
    config = make_case(tmp_path / "case")
    plan = dcmread(config.rtplan_path)
    plan.file_meta.TransferSyntaxUID = syntax
    encoded = tmp_path / "encoded.dcm"
    dcmwrite(encoded, plan, enforce_file_format=True)
    payload = dataset_bytes(encoded)
    raw = tmp_path / "raw.dcm"
    raw.write_bytes(payload)
    with pytest.raises(InvalidDicomError):
        dcmread(raw)
    output = tmp_path / "prepared"
    wrapped = normalize_part10(raw, output)
    check = dcmread(wrapped)
    assert check.file_meta.TransferSyntaxUID == syntax
    assert check.SOPInstanceUID == plan.SOPInstanceUID
    assert dataset_bytes(wrapped) == raw.read_bytes() == payload
    assert normalize_part10(raw, output) == wrapped
    assert normalize_part10(wrapped, tmp_path / "unused") == wrapped
    assert not (tmp_path / "unused").exists()


def test_repair_missing_prefix_and_meta(tmp_path):
    config = make_case(tmp_path / "case")
    plan = dcmread(config.rtplan_path)
    del plan.file_meta.ImplementationClassUID
    partial = tmp_path / "partial.dcm"
    dcmwrite(partial, plan)
    payload = dataset_bytes(partial)
    for remove_prefix in (False, True):
        if remove_prefix:
            partial.write_bytes(partial.read_bytes()[132:])
        wrapped = normalize_part10(partial, tmp_path / "prepared")
        assert dcmread(wrapped).file_meta.ImplementationClassUID
        assert dataset_bytes(wrapped) == payload


def test_unidentified_encapsulated_dose_is_rejected(tmp_path):
    config = make_case(tmp_path / "case")
    dose = dcmread(reference_dose(config, tmp_path / "reference.dcm"))
    dose.PixelData = encapsulate([b"test", b"test"])
    dose.file_meta.TransferSyntaxUID = RLELossless
    encoded = tmp_path / "encapsulated.dcm"
    dcmwrite(encoded, dose, enforce_file_format=True)
    raw = tmp_path / "raw.dcm"
    raw.write_bytes(dataset_bytes(encoded))
    with pytest.raises(ValueError, match="encapsulated Pixel Data"):
        normalize_part10(raw, tmp_path / "prepared")


def test_prepare_uses_wrapped_pair_and_keeps_job_inputs(tmp_path, capsys):
    config = make_case(tmp_path / "case")
    dose = reference_dose(config, tmp_path / "reference.dcm")
    raw_plan, raw_dose = tmp_path / "RP.dcm", tmp_path / "RD.dcm"
    raw_plan.write_bytes(dataset_bytes(config.rtplan_path))
    raw_dose.write_bytes(dataset_bytes(dose))
    config.rtplan_path = str(raw_plan)
    config.reference_rtdose_path = str(raw_dose)

    batch = tmp_path / "batch"
    ct_file = next(iter((tmp_path / "case" / "CT").glob("*.dcm")))
    assert main(["part10", str(raw_plan), str(ct_file), str(raw_dose), "-o", str(batch)]) == 1
    captured = capsys.readouterr()
    assert captured.out.count("Prepared Part 10 copy") == 2
    assert "found CT" in captured.err
    validate_job(config)
    runtime = json.loads(prepare_job(config).read_text())
    normalized_plan = runtime["config"]["rtplan_path"]
    normalized_dose = runtime["config"]["reference_rtdose_path"]
    assert runtime["dose_reference_rtplan_path"] == normalized_plan
    assert runtime["config"]["reference_rtdose_path"] != config.reference_rtdose_path
    assert dcmread(normalized_dose).ReferencedRTPlanSequence[0].ReferencedSOPInstanceUID == dcmread(normalized_plan).SOPInstanceUID
    assert (tmp_path / "case" / "result" / "job_config.json").is_file()
    saved_config = json.loads((tmp_path / "case" / "result" / "job_config.json").read_text())
    assert saved_config["rtplan_path"] == str(raw_plan) and saved_config["reference_rtdose_path"] == str(raw_dose)
    with pytest.raises(InvalidDicomError):
        dcmread(raw_plan)

    config.ct_directory = make_case(tmp_path / "other_ct").ct_directory
    with pytest.raises(ValueError, match="different FrameOfReferenceUID"):
        validate_job(config)
