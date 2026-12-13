"""Synthetic end-to-end tests of the finalize CLI; no OpenGATE or patient data."""

import json

import numpy as np
import pytest
from pydicom import dcmread
from pydicom.dataset import FileDataset, FileMetaDataset
from pydicom.uid import CTImageStorage, RTPlanStorage, ExplicitVRLittleEndian, generate_uid

from virtualdelta4mc.cli import main
from virtualdelta4mc.dicom_dose import write_rtdose
from virtualdelta4mc.mhd import read_mhd, write_mhd
from virtualdelta4mc.models import GridGeometry


def metadata(path, modality, sop, study, frame):
    instance = generate_uid()
    meta = FileMetaDataset()
    meta.MediaStorageSOPClassUID = sop
    meta.MediaStorageSOPInstanceUID = instance
    meta.TransferSyntaxUID = ExplicitVRLittleEndian
    ds = FileDataset(str(path), {}, file_meta=meta, preamble=b"\0" * 128)
    ds.SOPClassUID = sop
    ds.SOPInstanceUID = instance
    ds.Modality = modality
    ds.StudyInstanceUID = study
    ds.FrameOfReferenceUID = frame
    ds.PatientID = "SYNTHETIC"
    ds.save_as(str(path), enforce_file_format=True)

@pytest.fixture
def job(tmp_path):
    study, frame = generate_uid(), generate_uid()
    ct = tmp_path / "ct"
    ct.mkdir()
    plan = tmp_path / "plan.dcm"
    metadata(ct / "ct.dcm", "CT", CTImageStorage, study, frame)
    metadata(plan, "RTPLAN", RTPlanStorage, study, frame)
    grid = GridGeometry((4, 3, 2), (1., 1., 1.), (0., 0., 0.), frame_of_reference_uid=frame)
    raw = np.arange(1., 25.).reshape((2, 3, 4))
    mhd = tmp_path / "beam.mhd"
    write_mhd(mhd, raw, grid.spacing_xyz_mm, grid.origin_lps_mm)
    ref = write_rtdose(tmp_path / "tps.dcm", raw * 0.1, grid, ct, plan, dose_units="GY")
    out = tmp_path / "outputs"
    out.mkdir()
    runtime = {
        "config": {
            "ct_directory": str(ct), "rtplan_path": str(plan), "output_directory": str(out),
            "reference_rtdose_path": str(ref), "absolute_scale_override": None,
            "gamma_dose_percent": 3, "gamma_distance_mm": 2, "gamma_threshold_percent": 10,
            "gamma_local": False, "max_gamma": 2, "interpolation_fraction": 1,
        },
        "machine_model": {}, "grid": grid.to_dict(),
        "beam_jobs": [{
            "dose_mhd_path": str(mhd), "output_directory": str(tmp_path), "histories": 1000,
            "beam": {"number": 1, "beam_meterset_mu": 100},
        }],
    }
    return runtime, raw, ref, out


@pytest.mark.parametrize(("mode", "units", "array_key"), [
    ("tps_fit", "RELATIVE", "evaluated_dose_relative"),
    ("no_tps", "RELATIVE", None),
    ("override", "GY", "evaluated_dose_gy"),
    ("particles_per_mu", "GY", "evaluated_dose_gy"),
])
def test_export_units(job, tmp_path, capsys, mode, units, array_key):
    runtime, raw, _, out = job
    expected = raw * 0.1
    if mode == "no_tps":
        runtime["config"]["reference_rtdose_path"] = None
        expected = raw / raw.max()
    elif mode == "override":
        runtime["config"]["absolute_scale_override"] = 0.1
    elif mode == "particles_per_mu":
        runtime["machine_model"]["absolute_calibration"] = {"source_particles_per_mu": 0.8}
        beam = runtime["beam_jobs"][0]
        (tmp_path / "simulation_manifest.json").write_text(json.dumps({
            "beam_number": 1, "requested_histories": 1000, "actual_histories": 800,
            "dose_path": beam["dose_mhd_path"],
        }))

    runtime_path = tmp_path / "runtime.json"
    runtime_path.write_text(json.dumps(runtime), encoding="utf-8")
    assert main(["finalize", str(runtime_path)]) == 0
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert json.loads(capsys.readouterr().out) == summary
    ds = dcmread(out / "VirtualDelta4MC_RTDose.dcm")
    assert ds.DoseUnits == summary["dicom_dose_units"] == units
    assert ds.DoseComment == summary["evaluated_dose_basis"]
    assert ds.DoseComment in (out / "report.html").read_text(encoding="utf-8")
    np.testing.assert_allclose(ds.pixel_array * float(ds.DoseGridScaling), expected, rtol=0, atol=1e-8)
    np.testing.assert_allclose(read_mhd(out / "mc_dose_lps.mhd")[0], expected, rtol=1e-6)

    npz = out / "comparison_metrics.npz"
    if array_key is None:
        assert summary["gamma"] is None and not npz.exists()
    else:
        assert summary["gamma"]["pass rate (γ≤1)"] == "100.000%"
        with np.load(npz, allow_pickle=False) as metrics:
            assert metrics["evaluated_dose_units"].item() == units
            assert metrics["evaluated_dose_basis"].item() == ds.DoseComment
            assert set(metrics.files) & {"evaluated_dose_relative", "evaluated_dose_gy"} == {array_key}
            np.testing.assert_allclose(metrics[array_key], expected, rtol=1e-6)
            np.testing.assert_allclose(metrics["reference_dose_gy"], raw * 0.1, rtol=1e-6)


@pytest.mark.parametrize("reference_units", ["RELATIVE", "CODED", None])
def test_reject_reference_with_non_gy_units(job, tmp_path, reference_units):
    runtime, _, ref, out = job
    ds = dcmread(ref)
    if reference_units is None:
        del ds.DoseUnits
    else:
        ds.DoseUnits = reference_units
    ds.save_as(ref, enforce_file_format=True)
    runtime_path = tmp_path / "runtime.json"
    runtime_path.write_text(json.dumps(runtime), encoding="utf-8")
    with pytest.raises(ValueError, match="TPS reference RTDOSE must have DoseUnits=GY"):
        main(["finalize", str(runtime_path)])
    assert not (out / "VirtualDelta4MC_RTDose.dcm").exists()


def test_absolute_particles_per_mu_needs_realized_counts(job, tmp_path):
    runtime, _, _, out = job
    runtime["machine_model"]["absolute_calibration"] = {"source_particles_per_mu": 1.0}
    runtime_path = tmp_path / "runtime.json"
    runtime_path.write_text(json.dumps(runtime))
    with pytest.raises(ValueError, match="needs actual primary histories"):
        main(["finalize", str(runtime_path)])
    assert not (out / "VirtualDelta4MC_RTDose.dcm").exists()


def test_comparison_maps_use_native_tps_grid(job, tmp_path):
    import SimpleITK as sitk
    from virtualdelta4mc.resample import resample_array

    runtime, raw, target, out = job
    grid = GridGeometry.from_dict(runtime["grid"])
    direction = (0., 1., 0., -1., 0., 0., 0., 0., 1.)
    reference_grid = GridGeometry(
        (3, 3, 2), (0.75, 1, 1), (0, 2, 0), direction, grid.frame_of_reference_uid
    )
    expected = resample_array(raw * 0.1, grid, reference_grid)
    write_rtdose(target, expected, reference_grid, runtime["config"]["ct_directory"], runtime["config"]["rtplan_path"])
    runtime["config"]["absolute_scale_override"] = 0.1
    runtime_path = tmp_path / "runtime.json"
    runtime_path.write_text(json.dumps(runtime))
    assert main(["finalize", str(runtime_path)]) == 0
    with np.load(out / "comparison_metrics.npz", allow_pickle=False) as metrics:
        assert metrics["gamma"].shape == reference_grid.size_xyz[::-1]
        np.testing.assert_allclose(metrics["evaluated_dose_gy"], expected, atol=1e-6)
    gamma_image = sitk.ReadImage(str(out / "gamma_map.mhd"))
    assert gamma_image.GetDirection() == direction
    assert gamma_image.GetOrigin() == reference_grid.origin_lps_mm
