"""Synthetic DICOM fixtures for phantom preparation and a transport pilot."""

import json
from pathlib import Path

import numpy as np
import pytest
from pydicom import dcmread
from pydicom.dataset import FileDataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import CTImageStorage, ExplicitVRLittleEndian, RTPlanStorage, RTStructureSetStorage, generate_uid

from virtualdelta4mc.dicom_dose import write_rtdose
from virtualdelta4mc.job import prepare_job
from virtualdelta4mc.models import GridGeometry, JobConfig
from virtualdelta4mc.rtplan import transport_parameters


def dataset(sop_class, modality, study, series, frame, **values):
    uid = generate_uid()
    ds = FileDataset(
        None, {},
        file_meta=FileMetaDataset(
            MediaStorageSOPClassUID=sop_class, MediaStorageSOPInstanceUID=uid,
            TransferSyntaxUID=ExplicitVRLittleEndian,
        ),
        preamble=bytes(128),
    )
    for key, value in {
        "SOPClassUID": sop_class, "SOPInstanceUID": uid, "Modality": modality,
        "StudyInstanceUID": study, "SeriesInstanceUID": series, "FrameOfReferenceUID": frame,
        "PatientName": "Synthetic^Water", "PatientID": "SYNTHETIC",
        "StudyDate": "20261212", "StudyTime": "120000", **values,
    }.items():
        setattr(ds, key, value)
    return ds


def item(**values):
    from pydicom.dataset import Dataset
    ds = Dataset()
    for key, value in values.items():
        setattr(ds, key, value)
    return ds


def make_case(directory: Path, *, phantom_plan: bool = True) -> JobConfig:
    directory.mkdir(parents=True, exist_ok=True)
    study, ct_series, frame = generate_uid(), generate_uid(), generate_uid()
    ct_dir = directory / "CT"
    ct_dir.mkdir()
    for i in range(12):
        image = dataset(
            CTImageStorage, "CT", study, ct_series, frame,
            PatientPosition="HFS", Rows=12, Columns=12, InstanceNumber=i + 1,
            SamplesPerPixel=1, PhotometricInterpretation="MONOCHROME2", BitsAllocated=16,
            BitsStored=16, HighBit=15, PixelRepresentation=1, RescaleIntercept=0,
            RescaleSlope=1, SliceThickness=5, PixelSpacing=[5, 5],
            ImagePositionPatient=[-27.5, -27.5, -27.5 + 5 * i],
            ImageOrientationPatient=[1, 0, 0, 0, 1, 0],
            PixelData=np.zeros((12, 12), dtype="<i2").tobytes(),
        )
        image.save_as(ct_dir / f"CT_{i:03d}.dcm", enforce_file_format=True)
    struct = dataset(RTStructureSetStorage, "RTSTRUCT", study, generate_uid(), frame, StructureSetLabel="PHANTOM")
    struct.ReferencedFrameOfReferenceSequence = Sequence([item(
        FrameOfReferenceUID=frame,
        RTReferencedStudySequence=Sequence([item(RTReferencedSeriesSequence=Sequence([item(SeriesInstanceUID=ct_series)]))]),
    )])
    struct_path = directory / "RS.dcm"
    struct.save_as(struct_path, enforce_file_format=True)

    cps = []
    for index, (angle, weight) in enumerate(((358, 0), (0, 0.4), (0, 0.4), (2, 1))):
        cp = item(ControlPointIndex=index, GantryAngle=angle, CumulativeMetersetWeight=weight)
        if index == 0:
            cp.IsocenterPosition = [0, 0, 0]
            cp.PatientSupportAngle = 0
            cp.GantryRotationDirection = "CW"
            cp.BeamLimitingDeviceAngle = 0
            cp.BeamLimitingDeviceRotationDirection = "NONE"
            cp.NominalBeamEnergy = 6
            cp.BeamLimitingDevicePositionSequence = Sequence([
                item(RTBeamLimitingDeviceType="ASYMY", LeafJawPositions=[-70, 70]),
                item(RTBeamLimitingDeviceType="MLCX", LeafJawPositions=[-55] * 80 + [55] * 80),
            ])
        cps.append(cp)

    plan = dataset(
        RTPlanStorage, "RTPLAN", study if phantom_plan else generate_uid(),
        generate_uid(), frame if phantom_plan else generate_uid(),
        RTPlanLabel="PHANTOM", RTPlanGeometry="PATIENT",
        ReferencedStructureSetSequence=Sequence([item(
            ReferencedSOPClassUID=RTStructureSetStorage,
            ReferencedSOPInstanceUID=struct.SOPInstanceUID if phantom_plan else generate_uid(),
        )]),
        BeamSequence=Sequence([item(
            BeamNumber=1, BeamName="Short test arc", RadiationType="PHOTON",
            BeamType="DYNAMIC", TreatmentDeliveryType="TREATMENT", PrimaryDosimeterUnit="MU",
            SourceAxisDistance=1000, FinalCumulativeMetersetWeight=1, NumberOfControlPoints=len(cps),
            BeamLimitingDeviceSequence=Sequence([
                item(RTBeamLimitingDeviceType="ASYMY", NumberOfLeafJawPairs=1),
                item(RTBeamLimitingDeviceType="MLCX", NumberOfLeafJawPairs=80),
            ]),
            ControlPointSequence=Sequence(cps),
        )]),
        FractionGroupSequence=Sequence([item(
            FractionGroupNumber=1, NumberOfFractionsPlanned=1, NumberOfBeams=1,
            ReferencedBeamSequence=Sequence([item(ReferencedBeamNumber=1, BeamMeterset=100)]),
        )]),
    )
    plan_path = directory / "RP.dcm"
    plan.save_as(plan_path, enforce_file_format=True)
    machine = Path(__file__).resolve().parents[1] / "machine_models/elekta_versa_research_example.yaml"
    return JobConfig(
        str(ct_dir), str(plan_path), str(directory / "result"), str(machine),
        histories=25000, threads=1, interpolation_fraction=1,
        phantom_isocenter_lps_mm=None if phantom_plan else (0, 0, 0),
        phantom_rtstruct_path=str(struct_path) if not phantom_plan else None,
    )


def test_plan_derivation_and_meterset_intervals(tmp_path):
    config = make_case(tmp_path, phantom_plan=False)
    runtime_path = prepare_job(config)
    runtime = json.loads(runtime_path.read_text())
    derived = dcmread(runtime["verification_rtplan_path"])
    structure = dcmread(config.phantom_rtstruct_path)
    source = dcmread(config.rtplan_path)
    assert derived.SOPInstanceUID != source.SOPInstanceUID
    assert derived.SeriesInstanceUID != source.SeriesInstanceUID
    assert derived.StudyInstanceUID == structure.StudyInstanceUID
    assert derived.FrameOfReferenceUID == structure.FrameOfReferenceUID
    assert derived.ReferencedStructureSetSequence[0].ReferencedSOPInstanceUID == structure.SOPInstanceUID
    assert derived.PlanIntent == "VERIFICATION" and derived.ApprovalStatus == "UNAPPROVED"
    assert derived.BeamSequence[0].ControlPointSequence[0].IsocenterPosition == [0, 0, 0]
    assert runtime["dose_reference_rtplan_path"] == runtime["verification_rtplan_path"]
    beam = runtime["beam_jobs"][0]
    assert beam["histories"] == config.histories
    intervals = transport_parameters(beam["rtplan_path"], 100)
    np.testing.assert_allclose(intervals["weight"], [40, 60])
    np.testing.assert_allclose(intervals["gantry angle"], [359, 1])
    np.testing.assert_allclose(intervals["jaws 1"], [-70, -70])


def test_dose_comparison_checks_plan_uid(tmp_path):
    config = make_case(tmp_path)
    plan = dcmread(config.rtplan_path)
    grid = GridGeometry((2, 2, 2), (5, 5, 5), (0, 0, 0), frame_of_reference_uid=plan.FrameOfReferenceUID)
    reference_path = write_rtdose(tmp_path / "RD.dcm", np.ones((2, 2, 2)), grid, config.ct_directory, config.rtplan_path)
    config.reference_rtdose_path = str(reference_path)
    runtime = json.loads(prepare_job(config).read_text())
    assert runtime["dose_reference_rtplan_path"] == config.rtplan_path
    bad_dose = dcmread(reference_path)
    bad_dose.ReferencedRTPlanSequence[0].ReferencedSOPInstanceUID = generate_uid()
    bad_dose.save_as(reference_path, enforce_file_format=True)
    with pytest.raises(ValueError, match="must reference the selected phantom"):
        prepare_job(config)
