"""Show which CT series VirtualDelta4MC selects and compare its DICOM UIDs."""

import argparse
from pathlib import Path

import SimpleITK as sitk
from pydicom import dcmread
from pydicom.errors import InvalidDicomError

from virtualdelta4mc.ct import find_ct_series
from virtualdelta4mc.dicom_dose import validate_tps_reference_identity
from virtualdelta4mc.job import _phantom_plan_matches
from virtualdelta4mc.models import JobConfig


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job_config", type=Path, help="Job JSON written by the GUI")
    args = parser.parse_args()
    try:
        return check_job(JobConfig.load(args.job_config))
    except InvalidDicomError as exc:
        parser.exit(1, f"DICOM header check failed. Select the Part 10 plan and dose copies. {exc}\n")
    except (OSError, ValueError, AttributeError) as exc:
        parser.exit(1, f"Cannot check the job. {exc}\n")


def check_job(job: JobConfig) -> int:
    if not job.reference_rtdose_path:
        raise ValueError("The job does not select a TPS RTDOSE.")
    print(f"RTPLAN   {job.rtplan_path}")
    print(f"RTDOSE   {job.reference_rtdose_path}")
    print(f"CT folder   {job.ct_directory}")
    plan = dcmread(job.rtplan_path, stop_before_pixels=True)
    dose = dcmread(job.reference_rtdose_path, stop_before_pixels=True)
    if plan.get("Modality") != "RTPLAN" or dose.get("Modality") != "RTDOSE":
        raise ValueError("The job must select RTPLAN in the plan field and RTDOSE in the dose field.")
    validate_tps_reference_identity(dose, plan.SOPInstanceUID, plan.StudyInstanceUID, plan.FrameOfReferenceUID)
    if dose.get("DoseUnits") != "GY":
        raise ValueError("The TPS reference dose must use GY units.")
    print("The dose references this plan and shares its Study and Frame of Reference.")

    selected_uid, _ = find_ct_series(job.ct_directory)
    matching = []
    for series_uid in sitk.ImageSeriesReader.GetGDCMSeriesIDs(job.ct_directory) or []:
        files = sitk.ImageSeriesReader.GetGDCMSeriesFileNames(job.ct_directory, series_uid)
        if not files:
            continue
        ct = dcmread(files[0], force=True, stop_before_pixels=True, specific_tags=(
            "Modality", "StudyInstanceUID", "FrameOfReferenceUID",
        ))
        label = "SELECTED" if series_uid == selected_uid else "OTHER"
        if ct.get("Modality") != "CT":
            print(f"{label} {series_uid}  modality {ct.get('Modality', 'unknown')}")
            continue
        study_match = ct.get("StudyInstanceUID") == plan.StudyInstanceUID
        frame_match = ct.get("FrameOfReferenceUID") == plan.FrameOfReferenceUID
        print(f"{label} {series_uid}  {len(files)} slice(s)  "
              f"Study {'matches' if study_match else 'DIFFERS'}  "
              f"Frame {'matches' if frame_match else 'DIFFERS'}")
        print(f"  First slice   {files[0]}")
        if study_match and frame_match and _phantom_plan_matches(plan, ct):
            matching.append(series_uid)

    if selected_uid in matching:
        print("The selected CT passes the plan identity check.")
        return 0
    if matching:
        print("CT series in this folder that pass the identity check")
        print("\n".join(matching))
        print("Select a folder containing only the TPS phantom CT series used for the verification plan.")
    else:
        print("No CT series in this folder passes the plan identity check.")
        print("Select the CT series from the same TPS verification export as the plan and dose.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
