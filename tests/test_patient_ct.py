"""Synthetic heterogeneous patient-style DICOM and calibrated total-plan dose."""

from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pydicom
import pytest
import SimpleITK as sitk
import yaml

from test_phantom_job import item, make_case
from virtualdelta4mc.ct_calibration import load_ct_calibration, map_ct_materials
from virtualdelta4mc.dicom_dose import DOSE_MEDIUM_TAG, load_rtdose, write_rtdose
from virtualdelta4mc.finalize import finalize_job
from virtualdelta4mc.job import prepare_job, validate_job
from virtualdelta4mc.mhd import write_mhd
from virtualdelta4mc.models import GridGeometry


ROOT = Path(__file__).resolve().parents[1]
SYNTHETIC_CURVE = ROOT / "ct_calibrations/ct2ed_synthetic_example.yml"


def make_patient_case(directory: Path, *, reference_level=2.0, second_beam=True):
    config = make_case(directory)
    config.mode = "patient"
    config.patient_rtstruct_path = str(directory / "RS.dcm")
    config.ct_calibration_path = str(SYNTHETIC_CURVE)
    center = np.array([14.0, -30.0, 16.0])
    angle = np.deg2rad(17)
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0],
                         [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
    orientation = np.r_[rotation[:, 0], rotation[:, 1]]
    for z, path in enumerate(sorted(Path(config.ct_directory).glob("*.dcm"))):
        ds = pydicom.dcmread(path)
        ds.ImageOrientationPatient = [f"{v:.10f}" for v in orientation]
        ds.ImagePositionPatient = [f"{v:.9f}" for v in rotation @ np.array(ds.ImagePositionPatient) + center]
        ds.RescaleType = "HU"
        ds.RescaleSlope = 2
        ds.RescaleIntercept = -1000 + 2 * (z % 2)
        ds.add_new(0x00280120, "SS", -2000)
        ds.Manufacturer = "Synthetic"
        ds.KVP = 120
        hu = np.full((12, 12), -1000)
        hu[1:11, 1:11] = 0
        hu[2:6, 3:8] = -750
        hu[6:9, 2:10] = -100
        hu[8:11, 3:10] = 780
        stored = ((hu - int(ds.RescaleIntercept)) // 2).astype("<i2")
        stored[0, :] = -2000
        ds.PixelData = stored.tobytes()
        ds.save_as(path, enforce_file_format=True)
    plan = pydicom.dcmread(config.rtplan_path)
    plan.RTPlanLabel = "SYNTH_PATIENT"
    plan.BeamSequence[0].ControlPointSequence[0].IsocenterPosition = center.tolist()
    group = plan.FractionGroupSequence[0]
    group.NumberOfFractionsPlanned = 5
    if second_beam:
        beam = deepcopy(plan.BeamSequence[0])
        beam.BeamNumber = 2
        beam.BeamName = "Second test arc"
        for cp, angle in zip(beam.ControlPointSequence, [88, 90, 90, 92], strict=True):
            cp.GantryAngle = angle
        plan.BeamSequence.append(beam)
        group.NumberOfBeams = 2
        group.ReferencedBeamSequence.append(item(ReferencedBeamNumber=2, BeamMeterset=200))
    plan.save_as(config.rtplan_path, enforce_file_format=True)
    grid = GridGeometry((5, 5, 5), (5, 5, 5), tuple(center - 10), frame_of_reference_uid=plan.FrameOfReferenceUID)
    config.reference_rtdose_path = str(write_rtdose(
        directory / "RD.dcm", np.full((5, 5, 5), reference_level), grid, config.ct_directory, config.rtplan_path,
        dose_to_medium=True,
    ))
    return config


def test_patient_native_ct_preparation_and_medium(tmp_path):
    config = make_patient_case(tmp_path)
    runtime = json.loads(prepare_job(config).read_text())
    assert runtime["fractions_in_export"] == 5
    assert runtime["verification_rtplan_path"] is None
    assert runtime["dose_reference_rtplan_path"] == config.rtplan_path
    assert runtime["isocenter_lps_mm"] == [14.0, -30.0, 16.0]
    np.testing.assert_allclose(runtime["gate_image_center_translation_mm"], [0, 0, 0], atol=1e-8)
    ct = sitk.ReadImage(runtime["ct_mhd_path"])
    labels = sitk.ReadImage(runtime["patient_material_mhd_path"])
    assert ct.GetDirection() == labels.GetDirection()
    assert ct.GetDirection()[0] != 1
    assert ct.GetOrigin() == labels.GetOrigin()
    hu = sitk.GetArrayFromImage(ct)
    label_data = sitk.GetArrayFromImage(labels)
    assert set(np.unique(hu[np.isfinite(hu)])) == {-1000.0, -750.0, -100.0, 0.0, 780.0}
    np.testing.assert_array_equal(label_data == 0, np.isnan(hu))
    audit = runtime["patient_ct_materials"]
    assert audit["pixel_padding_voxels"] == 144
    assert len(audit["used_material_bins"]) == 5
    assert audit["observed_hu_range"] == [-1000.0, 780.0]
    assert sum(bin["voxel_count"] for bin in audit["used_material_bins"]) == label_data.size - 144
    assert {bin["base_material"] for bin in audit["used_material_bins"]} == {
        "G4_AIR", "G4_LUNG_ICRP", "G4_ADIPOSE_TISSUE_ICRP", "G4_TISSUE_SOFT_ICRP", "G4_BONE_CORTICAL_ICRP",
    }

    reference = pydicom.dcmread(config.reference_rtdose_path)
    del reference[DOSE_MEDIUM_TAG]
    reference.save_as(config.reference_rtdose_path, enforce_file_format=True)
    with pytest.raises(ValueError, match="TPS dose medium is absent"):
        validate_job(config)
    config.reference_dose_medium = "medium"
    validate_job(config)
    reference.add_new(DOSE_MEDIUM_TAG, "CS", "DOSE_TO_WATER")
    reference.save_as(config.reference_rtdose_path, enforce_file_format=True)
    with pytest.raises(ValueError, match="DOSE_TO_WATER"):
        validate_job(config)


def test_patient_reference_requires_native_series_and_whole_plan(tmp_path):
    config = make_patient_case(tmp_path)
    config.beam_numbers = [1]
    with pytest.raises(ValueError, match="every patient treatment beam"):
        validate_job(config)
    config.beam_numbers = None
    wrong_case = make_case(tmp_path / "wrong")
    config.ct_directory = wrong_case.ct_directory
    with pytest.raises(ValueError, match="one CT series referenced"):
        validate_job(config)


def test_patient_ct_rejects_in_plane_slice_shift(tmp_path):
    config = make_patient_case(tmp_path)
    path = Path(config.ct_directory) / "CT_006.dcm"
    image = pydicom.dcmread(path)
    image.ImagePositionPatient[0] += 1
    image.save_as(path, enforce_file_format=True)
    with pytest.raises(ValueError, match="shifted in plane"):
        validate_job(config)


def test_ct_calibration_csv_outside_range_and_scanner_match(tmp_path):
    path = tmp_path / "ct.yml"
    (tmp_path / "curve.csv").write_text("hu,mass_density_g_cm3\n-1000,0.001\n0,1.0\n1000,1.6\n")
    path.write_text(
        "calibration_id: synthetic-mass-density\ncurve_quantity: mass_density_g_cm3\ncurve_csv: curve.csv\n"
        "max_bin_width: 0.02\ntissues: [[-1000, G4_AIR], [-900, G4_LUNG_ICRP], [-100, G4_TISSUE_SOFT_ICRP]]\n"
        "scanner_match: {Manufacturer: Synthetic, KVP: 120}\n"
    )
    calibration = load_ct_calibration(path)
    calibration.check_scanner({"Manufacturer": "Synthetic", "KVP": "120.0"})
    with pytest.raises(ValueError, match="KVP mismatch"):
        calibration.check_scanner({"Manufacturer": "Synthetic", "KVP": "140"})
    labels, audit = map_ct_materials(np.array([[[-1000.0, -900.0, 1000.0, np.nan]]]), calibration)
    assert list(labels.flat)[-1] == 0
    assert audit["used_material_bins"][-1]["hu_max"] == 1000
    assert audit["used_material_bins"][1]["base_material"] == "G4_LUNG_ICRP"
    for index, exact in enumerate([0.001, 0.1009, 1.6]):
        assert abs(audit["used_material_bins"][index]["curve_value"] - exact) <= 0.01 + 1e-12
    with pytest.raises(ValueError, match="outside the calibrated HU range"):
        map_ct_materials(np.array([[[1001.0]]]), calibration)


def test_patient_absolute_course_fractions_and_plan_export(tmp_path):
    config = make_patient_case(tmp_path, reference_level=5.0)
    model = yaml.safe_load(Path(config.machine_model_path).read_text())
    model["absolute_calibration"]["source_particles_per_mu"] = 2.0
    model_path = tmp_path / "model.yml"
    model_path.write_text(yaml.safe_dump(model))
    config.machine_model_path = str(model_path)
    runtime_path = prepare_job(config)
    runtime_bytes = runtime_path.read_bytes()
    runtime = json.loads(runtime_bytes)
    grid = GridGeometry.from_dict(runtime["grid"])
    for beam, histories, raw_dose in zip(runtime["beam_jobs"], (10, 20), (0.02, 0.03), strict=True):
        path = Path(beam["dose_mhd_path"])
        write_mhd(path, np.full(grid.size_xyz[::-1], raw_dose), grid.spacing_xyz_mm, grid.origin_lps_mm, grid.direction)
        (path.parent / "simulation_manifest.json").write_text(json.dumps({
            "runtime_sha256": sha256(runtime_bytes).hexdigest(),
            "beam_number": beam["beam"]["number"],
            "actual_histories": histories,
            "dose_path": str(path),
            "patient_geant4_materials": [{"label": 1, "density_g_cm3": 1, "red_relative_to_water": 1}],
        }))
    summary = finalize_job(runtime_path)
    assert summary["fractions_in_export"] == 5
    assert summary["gamma"]["pass rate (γ≤1)"] == "100.000%"
    assert [row["mu_in_exported_dose"] for row in summary["beam_scaling"]] == [500.0, 1000.0]
    result, output_grid, ds = load_rtdose(summary["outputs"]["rtdose"])
    np.testing.assert_allclose(result, 5.0, rtol=1e-7)
    np.testing.assert_allclose(output_grid.direction, grid.direction)
    assert ds.DoseUnits == "GY" and ds.DoseSummationType == "PLAN"
    assert ds[DOSE_MEDIUM_TAG].value == "DOSE_TO_MEDIUM"
    assert ds.ReferencedRTPlanSequence[0].ReferencedSOPInstanceUID == pydicom.dcmread(config.rtplan_path).SOPInstanceUID


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Create a synthetic heterogeneous patient-style DICOM case")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--histories", type=int, default=25000)
    args = parser.parse_args()
    directory = args.directory.resolve()
    config = make_patient_case(directory)
    config.histories = args.histories
    path = directory / "patient_job.json"
    config.save(path)
    print(path)
