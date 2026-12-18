from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
import copy
import json
import math
import numpy as np
import yaml

from .ct import _sitk, read_ct, read_patient_ct, resample_identity_lps, write_prepared_ct
from .ct_calibration import load_ct_calibration, map_ct_materials, scanner_attributes
from .dicom_dose import (
    _first_ct_dataset, load_tps_reference_rtdose, validate_patient_dose_reference, validate_tps_reference_identity,
)
from .models import BeamSummary, JobConfig, PlanSummary
from .part10 import normalize_part10, read_rt_dicom
from .rtplan import _transport_parameters, inspect_rtplan, selected_beam_numbers


def load_machine_model(path: str | Path, *, phantom: bool = True) -> dict:
    model = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    if not isinstance(model, dict):
        raise ValueError("Machine model YAML must contain a mapping")
    required = {"name", "backend", "head_model", "source"}
    if phantom:
        required.add("ct_materials")
    missing = required - set(model)
    if missing:
        raise ValueError(f"Machine model is missing: {sorted(missing)}")
    if model["backend"] != "opengate10" or model["head_model"] != "elekta_versa_hd":
        raise ValueError("Version 0.1 implements the OpenGATE 10 Elekta Versa HD/Agility backend")
    return model


def _pydicom():
    try:
        import pydicom
    except ImportError as exc:
        raise RuntimeError("pydicom is required: pip install pydicom") from exc
    return pydicom


def _phantom_plan_matches(plan, phantom_ct) -> bool:
    return (
        plan.get("RTPlanGeometry") == "PATIENT"
        and plan.get("StudyInstanceUID") == phantom_ct.StudyInstanceUID
        and plan.get("FrameOfReferenceUID") == phantom_ct.FrameOfReferenceUID
        and len(plan.get("ReferencedStructureSetSequence", [])) == 1
        and bool(plan.ReferencedStructureSetSequence[0].get("ReferencedSOPInstanceUID"))
    )


def _read_phantom_rtstruct(path, phantom_ct):
    pydicom = _pydicom()
    from pydicom.uid import RTStructureSetStorage

    structure = pydicom.dcmread(str(path), stop_before_pixels=True)
    if structure.get("SOPClassUID") != RTStructureSetStorage or structure.get("StudyInstanceUID") != phantom_ct.StudyInstanceUID:
        raise ValueError("Select an RT Structure Set from the phantom CT study")
    for frame in structure.get("ReferencedFrameOfReferenceSequence", []):
        if frame.get("FrameOfReferenceUID") != phantom_ct.FrameOfReferenceUID:
            continue
        for study in frame.get("RTReferencedStudySequence", []):
            for series in study.get("RTReferencedSeriesSequence", []):
                if series.get("SeriesInstanceUID") == phantom_ct.SeriesInstanceUID:
                    return structure
    raise ValueError("The RT Structure Set must reference the selected phantom CT series and Frame of Reference")


def _read_patient_rtstruct(path, plan):
    from pydicom.uid import RTStructureSetStorage

    structure = _pydicom().dcmread(path, stop_before_pixels=True)
    if (structure.get("SOPClassUID") != RTStructureSetStorage or
            structure.get("StudyInstanceUID") != plan.StudyInstanceUID):
        raise ValueError("Select the RTSTRUCT from the patient RTPLAN study")
    references = plan.get("ReferencedStructureSetSequence", [])
    if len(references) != 1 or references[0].get("ReferencedSOPInstanceUID") != structure.get("SOPInstanceUID"):
        raise ValueError("Select the RTSTRUCT that the patient RTPLAN references")
    if any(roi.get("ROIPhysicalPropertiesSequence") for roi in structure.get("RTROIObservationsSequence", [])):
        raise ValueError("Patient RTSTRUCT contains ROI physical properties. This version models materials from CT only.")
    return structure


def _patient_course(plan, beam_numbers) -> tuple[list[int], int]:
    groups = plan.get("FractionGroupSequence", [])
    if len(groups) != 1:
        raise ValueError("Patient whole-plan calculation supports one RTPLAN fraction group")
    group = groups[0]
    fractions = int(group.get("NumberOfFractionsPlanned") or 0)
    if fractions <= 0 or int(group.get("NumberOfBrachyApplicationSetups") or 0):
        raise ValueError("Patient plan requires a positive planned fraction count and an external photon beam course")
    by_number = {int(beam.BeamNumber): beam for beam in plan.BeamSequence}
    if len(by_number) != len(plan.BeamSequence):
        raise ValueError("Patient plan contains duplicate beam numbers")
    delivery = []
    seen = set()
    for ref in group.get("ReferencedBeamSequence", []):
        number = int(ref.ReferencedBeamNumber)
        if number not in by_number or number in seen:
            raise ValueError("Patient fraction group has missing or duplicate beam references")
        seen.add(number)
        beam = by_number[number]
        mu = float(ref.get("BeamMeterset") or 0)
        if beam.get("TreatmentDeliveryType") == "SETUP" and mu == 0:
            continue
        if not math.isfinite(mu) or mu <= 0 or beam.get("RadiationType") != "PHOTON":
            raise ValueError("Every patient treatment beam must be a photon beam with positive finite MU")
        if beam.get("ReferencedBolusSequence") or int(beam.get("NumberOfBoli") or 0):
            raise ValueError("Patient plan references treatment bolus. This version models materials from CT only.")
        if beam.get("EnhancedRTBeamLimitingDeviceDefinitionFlag") == "YES":
            raise ValueError("Patient beam uses enhanced beam-limiting device definitions outside this backend")
        delivery.append(number)
    if not delivery or (beam_numbers is not None and
                        (len(beam_numbers) != len(delivery) or set(beam_numbers) != set(delivery))):
        raise ValueError("Select every patient treatment beam in the fraction group for PLAN dose export")
    return sorted(delivery), fractions


def _fraction_group(plan, beam_numbers: list[int]):
    selected = set(beam_numbers)
    matches = [
        group for group in plan.get("FractionGroupSequence", [])
        if selected <= {int(ref.ReferencedBeamNumber) for ref in group.get("ReferencedBeamSequence", [])}
    ]
    if len(matches) != 1:
        raise ValueError("The selected beams must belong to one unambiguous RTPLAN fraction group")
    for group in plan.FractionGroupSequence:
        if group is not matches[0] and selected & {int(ref.ReferencedBeamNumber) for ref in group.get("ReferencedBeamSequence", [])}:
            raise ValueError("A selected beam appears in more than one RTPLAN fraction group")
    return matches[0]


def derive_verification_plan(
    rtplan_path: str | Path, beam_numbers: list[int], phantom_isocenter_lps_mm,
    frame_of_reference_uid: str | None, output_path: str | Path, *,
    phantom_ct=None, phantom_rtstruct=None,
) -> Path:
    pydicom = _pydicom()
    from pydicom.dataset import Dataset
    from pydicom.sequence import Sequence
    from pydicom.uid import generate_uid

    ds = pydicom.dcmread(str(rtplan_path))
    matches = [b for b in ds.BeamSequence if int(b.BeamNumber) in set(beam_numbers)]
    if len(matches) != len(beam_numbers):
        raise ValueError("Selected beams were not uniquely found")
    out = copy.deepcopy(ds)
    out.SOPInstanceUID = generate_uid()
    out.file_meta.MediaStorageSOPInstanceUID = out.SOPInstanceUID
    out.RTPlanLabel = ("VD4_" + str(getattr(out, "RTPlanLabel", "PLAN")))[:16]
    out.RTPlanName = "VirtualDelta4MC verification plan"
    out.ApprovalStatus = "UNAPPROVED"
    for keyword in ("ReviewDate", "ReviewTime", "ReviewerName"):
        if keyword in out:
            delattr(out, keyword)
    out.SeriesInstanceUID = generate_uid()
    out.PlanIntent = "RESEARCH"
    out.RTPlanGeometry = "PATIENT"
    if frame_of_reference_uid:
        out.FrameOfReferenceUID = frame_of_reference_uid
    if phantom_ct is not None:
        for keyword in ("PatientName", "PatientID", "PatientBirthDate", "PatientSex", "SpecificCharacterSet",
                        "StudyInstanceUID", "StudyID", "StudyDate", "StudyTime",
                        "AccessionNumber", "ReferringPhysicianName"):
            if keyword in phantom_ct:
                setattr(out, keyword, copy.deepcopy(phantom_ct.get(keyword)))
            elif keyword in out:
                delattr(out, keyword)
    if phantom_rtstruct is not None:
        ref = Dataset()
        ref.ReferencedSOPClassUID = phantom_rtstruct.SOPClassUID
        ref.ReferencedSOPInstanceUID = phantom_rtstruct.SOPInstanceUID
        out.ReferencedStructureSetSequence = Sequence([ref])
        out.PlanIntent = "VERIFICATION"
    elif phantom_ct is not None and _phantom_plan_matches(ds, phantom_ct):
        out.PlanIntent = "VERIFICATION"
    elif "ReferencedStructureSetSequence" in out:
        del out.ReferencedStructureSetSequence

    out.BeamSequence = Sequence([copy.deepcopy(b) for b in matches])
    for beam in out.BeamSequence:
        for cp in getattr(beam, "ControlPointSequence", []):
            if hasattr(cp, "IsocenterPosition"):
                cp.IsocenterPosition = [f"{float(v):.6f}" for v in phantom_isocenter_lps_mm]
            if "ReferencedDoseReferenceSequence" in cp:
                del cp.ReferencedDoseReferenceSequence
    group = _fraction_group(out, beam_numbers)
    refs = [x for x in group.ReferencedBeamSequence if int(x.ReferencedBeamNumber) in set(beam_numbers)]
    for ref in refs:
        for keyword in ("BeamDose", "BeamDoseSpecificationPoint", "ReferencedDoseReferenceUID"):
            if keyword in ref:
                delattr(ref, keyword)
    group.ReferencedBeamSequence = Sequence(refs)
    group.NumberOfBeams = len(refs)
    group.NumberOfFractionsPlanned = 1
    out.FractionGroupSequence = Sequence([group])
    for keyword in ("ReferencedDoseSequence", "DoseReferenceSequence", "PrescriptionDescription"):
        if hasattr(out, keyword):
            delattr(out, keyword)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out.save_as(str(output_path), enforce_file_format=True)
    return output_path


def split_rtplan_by_beam(rtplan_path: str | Path, beam_number: int, output_path: str | Path) -> Path:
    pydicom = _pydicom()
    from pydicom.sequence import Sequence
    from pydicom.uid import generate_uid
    ds = pydicom.dcmread(str(rtplan_path))
    matches = [b for b in ds.BeamSequence if int(b.BeamNumber) == int(beam_number)]
    if len(matches) != 1:
        raise ValueError(f"Beam {beam_number} was not uniquely found")
    out = copy.deepcopy(ds)
    out.SOPInstanceUID = generate_uid()
    out.file_meta.MediaStorageSOPInstanceUID = out.SOPInstanceUID
    out.SeriesInstanceUID = generate_uid()
    out.ApprovalStatus = "UNAPPROVED"
    out.PlanIntent = "RESEARCH"
    for keyword in ("ReviewDate", "ReviewTime", "ReviewerName"):
        if keyword in out:
            delattr(out, keyword)
    out.BeamSequence = Sequence([copy.deepcopy(matches[0])])
    for fg in getattr(out, "FractionGroupSequence", []):
        refs = [x for x in getattr(fg, "ReferencedBeamSequence", []) if int(x.ReferencedBeamNumber) == int(beam_number)]
        fg.ReferencedBeamSequence = Sequence(refs)
        fg.NumberOfBeams = len(refs)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out.save_as(str(output_path), enforce_file_format=True)
    return output_path


@dataclass
class _ValidatedJob:
    plan: PlanSummary
    beams: list[BeamSummary]
    model: dict
    warnings: list[str]
    image: object
    ct: object
    structure: object | None
    iso: tuple[float, float, float]
    fractions: int
    labels: np.ndarray | None
    calibration_audit: dict | None
    reference_medium_source: str | None


def validate_job(config: JobConfig) -> list[str]:
    return _validate_job(config).warnings


def _validate_job(config: JobConfig) -> _ValidatedJob:
    warnings: list[str] = []
    if config.mode not in ("phantom", "patient"):
        raise ValueError("Job mode must be phantom or patient")
    patient = config.mode == "patient"
    if patient:
        if config.phantom_isocenter_lps_mm is not None or config.phantom_rtstruct_path:
            raise ValueError("Patient mode uses the original RTPLAN isocentre and patient RTSTRUCT")
        if config.absolute_scale_override is not None:
            raise ValueError("Use the commissioned source_particles_per_mu for absolute patient dose")
        if not config.patient_rtstruct_path or not config.ct_calibration_path:
            raise ValueError("Select the patient RTSTRUCT and scanner-specific CT calibration YAML")
    elif config.patient_rtstruct_path or config.ct_calibration_path or config.reference_dose_medium:
        raise ValueError("Select patient mode to use patient CT calibration or patient reference settings")
    if not Path(config.ct_directory).is_dir():
        raise ValueError(f"Select the CT directory: {config.ct_directory}")
    for label, value in (("CT directory", config.ct_directory), ("RTPLAN", config.rtplan_path), ("machine model", config.machine_model_path)):
        if not Path(value).exists():
            raise FileNotFoundError(f"{label} does not exist: {value}")
    if config.reference_rtdose_path and not Path(config.reference_rtdose_path).exists():
        raise FileNotFoundError(f"Reference RTDOSE does not exist: {config.reference_rtdose_path}")
    input_plan = read_rt_dicom(config.rtplan_path, "RTPLAN", stop_before_pixels=True)
    plan = inspect_rtplan(config.rtplan_path)
    model = load_machine_model(config.machine_model_path, phantom=not patient)
    labels = audit = reference_medium_source = None
    if patient:
        if (input_plan.get("RTPlanGeometry") != "PATIENT" or not input_plan.get("StudyInstanceUID") or
                not input_plan.get("FrameOfReferenceUID")):
            raise ValueError("Patient mode requires the original RTPLAN with patient geometry, Study and Frame of Reference")
        selected, fractions = _patient_course(input_plan, config.beam_numbers)
        ct_frame_uid = str(input_plan.FrameOfReferenceUID)
        structure = _read_patient_rtstruct(config.patient_rtstruct_path, input_plan)
        ct_image, ct = read_patient_ct(config.ct_directory, structure, input_plan.StudyInstanceUID, ct_frame_uid)
        for ds in (input_plan, structure):
            if ct.get("PatientID") and ds.get("PatientID") and ds.PatientID != ct.PatientID:
                raise ValueError("Patient CT, RTPLAN and RTSTRUCT contain different PatientID values")
        calibration = load_ct_calibration(config.ct_calibration_path)
        scanner = scanner_attributes(ct)
        calibration.check_scanner(scanner)
        labels, audit = map_ct_materials(_sitk().GetArrayViewFromImage(ct_image), calibration)
        audit["ct_scanner"] = scanner
        if calibration.synthetic_example:
            warnings.append("Synthetic CT calibration example selected. Use it for software testing only.")
        if not calibration.scanner_match:
            warnings.append("CT calibration has no scanner metadata constraints. Verify the scanner and reconstruction protocol.")
        if any(roi.get("RTROIInterpretedType") in ("SUPPORT", "FIXATION")
               for roi in structure.get("RTROIObservationsSequence", [])):
            warnings.append("Support or fixation ROIs are present. Transport includes only materials visible in the calibrated CT.")
        warnings.append("Patient mode uses CT-based tissue assignments and local dose to medium. No TPS-only couch or ROI density model is applied.")
    else:
        ct_image, ct_frame_uid, ct_series_uid = read_ct(config.ct_directory)
        ct = _first_ct_dataset(config.ct_directory, ct_series_uid)
        if not ct_frame_uid or not ct.get("StudyInstanceUID"):
            raise ValueError("The phantom CT must identify its Study and Frame of Reference")
        if ct.get("PatientPosition") not in (None, "", "HFS"):
            raise ValueError("This backend supports the head-first supine (HFS) CT-to-IEC convention")
        if not ct.get("PatientPosition"):
            warnings.append("Phantom CT PatientPosition is absent. The geometry assumes HFS.")
        structure = _read_phantom_rtstruct(config.phantom_rtstruct_path, ct) if config.phantom_rtstruct_path else None
        selected = selected_beam_numbers(plan, config.beam_numbers)
        fractions = 1
    if any(setup.get("PatientPosition") not in (None, "", "HFS") for setup in input_plan.get("PatientSetupSequence", [])):
        raise ValueError("This backend supports head-first supine (HFS) plans")
    beams = [b for b in plan.beams if b.number in selected]
    if not beams or {beam.number for beam in beams} != set(selected):
        raise ValueError("The selection contains a beam without a supported photon delivery")
    group = _fraction_group(input_plan, selected)
    if config.histories < len(beams):
        raise ValueError("Total histories must be at least the number of selected beams")
    if config.threads < 1:
        raise ValueError("Thread count must be at least one")
    if config.gamma_dose_percent <= 0 or config.gamma_distance_mm <= 0 or config.max_gamma < 1:
        raise ValueError("Gamma criteria must be positive and the search limit must cover gamma = 1")
    if not 0 <= config.gamma_threshold_percent <= 100 or config.interpolation_fraction < 1:
        raise ValueError("Invalid gamma threshold or interpolation fraction")
    if any(b.beam_meterset_mu <= 0 for b in beams):
        raise ValueError("Every selected beam must have a positive BeamMeterset")
    reference_iso = beams[0].isocenter_lps_mm
    for b in beams[1:]:
        if math.dist(reference_iso, b.isocenter_lps_mm) > 0.01:
            raise ValueError("Selected beams use different isocentres; version 0.1 requires one isocentre")
    if plan.frame_of_reference_uid and ct_frame_uid and plan.frame_of_reference_uid != ct_frame_uid and config.phantom_isocenter_lps_mm is None:
        raise ValueError("RTPLAN and phantom CT have different FrameOfReferenceUID values. Supply the phantom isocentre in phantom LPS coordinates or use a TPS verification RTPLAN on the phantom.")
    selected_iso = tuple(config.phantom_isocenter_lps_mm or reference_iso)
    if len(selected_iso) != 3 or not all(math.isfinite(float(x)) for x in selected_iso):
        raise ValueError("The isocentre must contain three finite LPS coordinates")
    continuous_index = ct_image.TransformPhysicalPointToContinuousIndex(selected_iso)
    size = ct_image.GetSize()
    if any(v < -0.5 or v > n - 0.5 for v, n in zip(continuous_index, size)):
        raise ValueError(f"The selected isocentre {selected_iso} lies outside the CT volume")
    if config.reference_rtdose_path:
        _, _, reference = load_tps_reference_rtdose(config.reference_rtdose_path)
        if patient:
            if ct.get("PatientID") and reference.get("PatientID") and ct.PatientID != reference.PatientID:
                raise ValueError("Patient CT and TPS RTDOSE contain different PatientID values")
            reference_medium_source = validate_patient_dose_reference(
                reference, structure.SOPInstanceUID, fractions, config.reference_dose_medium,
            )
        else:
            if not _phantom_plan_matches(input_plan, ct):
                raise ValueError("Select the TPS verification RTPLAN and RTDOSE for this phantom CT")
            if structure is not None and structure.SOPInstanceUID != input_plan.ReferencedStructureSetSequence[0].ReferencedSOPInstanceUID:
                raise ValueError("The phantom RTSTRUCT UID does not match the TPS verification RTPLAN reference")
            if math.dist(selected_iso, reference_iso) > 0.01:
                raise ValueError("The phantom isocentre must match the TPS verification RTPLAN when comparing dose")
            group_beams = {int(ref.ReferencedBeamNumber) for ref in group.ReferencedBeamSequence if float(ref.get("BeamMeterset", 0)) > 0}
            if int(group.get("NumberOfFractionsPlanned", 0)) != 1 or set(selected) != group_beams:
                raise ValueError("For PLAN dose comparison use all treatment beams from a TPS phantom plan for one delivery")
        validate_tps_reference_identity(reference, input_plan.SOPInstanceUID, ct.StudyInstanceUID, ct_frame_uid, patient=patient)
    warnings.extend(plan.warnings)
    expected_pairs = int(model.get("mlc_leaf_pairs", 80))
    for b in beams:
        if b.mlc_leaf_pairs != expected_pairs:
            raise ValueError(f"Beam {b.number} has {b.mlc_leaf_pairs} MLC pairs; model expects {expected_pairs}")
        source_beam = next(beam for beam in input_plan.BeamSequence if beam.BeamNumber == b.number)
        if patient:
            for cp in source_beam.ControlPointSequence:
                if "IsocenterPosition" in cp:
                    point = tuple(float(v) for v in cp.IsocenterPosition)
                    if len(point) != 3 or not all(math.isfinite(v) for v in point) or math.dist(point, selected_iso) > 0.01:
                        raise ValueError("Patient plan must use the same fixed isocentre throughout all delivery beams")
        _transport_parameters(source_beam, b.beam_meterset_mu)
        expected_energy = model.get("nominal_photon_energy_mv")
        if expected_energy is not None:
            cp_energies = [float(cp.NominalBeamEnergy) for cp in source_beam.ControlPointSequence if cp.get("NominalBeamEnergy") is not None]
            if not cp_energies or any(not math.isclose(value, float(expected_energy), abs_tol=0.01) for value in cp_energies):
                raise ValueError(f"Beam {b.number}: nominal photon energy must match the model ({expected_energy} MV)")
        if any(fluence.get("FluenceMode") == "NON_STANDARD" for fluence in source_beam.get("PrimaryFluenceModeSequence", [])):
            raise ValueError(f"Beam {b.number}: non-standard fluence mode is outside the flattened head model")
        if any(source_beam.get(name) for name in ("WedgeSequence", "BlockSequence", "CompensatorSequence")):
            raise ValueError(f"Beam {b.number} has a device outside the Versa head model")
    machine_names = set(model.get("accepted_treatment_machine_names", []))
    if machine_names:
        for b in beams:
            if b.machine_name not in machine_names:
                warnings.append(f"Beam {b.number} machine name '{b.machine_name}' is not in the model allow-list")
    return _ValidatedJob(
        plan, beams, model, warnings, ct_image, ct, structure, selected_iso,
        fractions, labels, audit, reference_medium_source,
    )


def prepare_job(config: JobConfig) -> Path:
    validated = _validate_job(config)
    patient = config.mode == "patient"
    warnings = validated.warnings
    out = Path(config.output_directory).resolve()
    out.mkdir(parents=True, exist_ok=True)
    part10_directory = out / "prepared" / "part10"
    input_plan_path = normalize_part10(config.rtplan_path, part10_directory, "RTPLAN")
    if input_plan_path != Path(config.rtplan_path).resolve():
        warnings.append(f"Prepared a Part 10 RTPLAN copy at {input_plan_path}.")
    input_dose_path = None
    if config.reference_rtdose_path:
        input_dose_path = normalize_part10(config.reference_rtdose_path, part10_directory, "RTDOSE")
        if input_dose_path != Path(config.reference_rtdose_path).resolve():
            warnings.append(f"Prepared a Part 10 RTDOSE copy at {input_dose_path}.")

    beams = validated.beams
    ct = validated.ct
    prepared = out / "prepared"
    image = validated.image if patient else resample_identity_lps(validated.image)
    ct_path, grid, translation = write_prepared_ct(
        image, config.ct_directory, prepared, validated.iso, str(ct.FrameOfReferenceUID),
        str(ct.SeriesInstanceUID), "patient_ct_lps.mhd" if patient else "phantom_identity_lps.mhd",
    )
    verification_plan = None
    patient_geometry = {}
    if patient:
        sitk = _sitk()
        material_image = sitk.GetImageFromArray(validated.labels)
        material_image.CopyInformation(image)
        materials_path = prepared / "patient_material_index_lps.mhd"
        sitk.WriteImage(material_image, str(materials_path), True)
        audit_path = prepared / "ct_calibration.json"
        audit_path.write_text(json.dumps(validated.calibration_audit, indent=2), encoding="utf-8")
        patient_geometry = {
            "patient_material_mhd_path": str(materials_path),
            "patient_calibration_audit_path": str(audit_path),
            "patient_ct_materials": validated.calibration_audit,
            "patient_rtstruct_sop_instance_uid": str(validated.structure.SOPInstanceUID),
            "patient_reference_medium_source": validated.reference_medium_source,
        }
        transport_plan = input_plan_path
        dose_reference_plan = input_plan_path
    else:
        input_plan = _pydicom().dcmread(input_plan_path, stop_before_pixels=True)
        verification_plan = derive_verification_plan(
            input_plan_path, [beam.number for beam in beams], validated.iso, grid.frame_of_reference_uid,
            prepared / "VirtualDelta4MC_Verification_RTPlan.dcm", phantom_ct=ct, phantom_rtstruct=validated.structure,
        )
        transport_plan = verification_plan
        if input_dose_path is not None:
            dose_reference_plan = input_plan_path
        elif validated.structure is not None or _phantom_plan_matches(input_plan, ct):
            dose_reference_plan = verification_plan
        else:
            dose_reference_plan = None
            warnings.append("No phantom RTSTRUCT link is available. The derived plan is for transport and RTDOSE export is unavailable.")
    expected = np.asarray([b.beam_meterset_mu for b in beams])
    expected = expected / expected.sum() * (config.histories - len(beams))
    integer_part = np.floor(expected).astype(np.int64)
    counts = integer_part + 1
    remainder = config.histories - int(counts.sum())
    counts[np.argsort(-(expected - integer_part), kind="stable")[:remainder]] += 1
    beam_jobs = []
    for beam, histories in zip(beams, counts, strict=True):
        beam_dir = out / "beams" / f"beam_{beam.number:03d}"
        beam_dir.mkdir(parents=True, exist_ok=True)
        plan_path = split_rtplan_by_beam(transport_plan, beam.number, beam_dir / "rtplan_single_beam.dcm")
        beam_jobs.append({
            "beam": asdict(beam),
            "histories": int(histories),
            "rtplan_path": str(plan_path),
            "output_directory": str(beam_dir),
            "dose_mhd_path": str(beam_dir / "dose.mhd"),
        })
    runtime_config = asdict(config)
    runtime_config["rtplan_path"] = str(input_plan_path)
    runtime_config["reference_rtdose_path"] = str(input_dose_path) if input_dose_path is not None else None
    model = validated.model
    if patient:
        model = {key: value for key, value in model.items() if key not in {"ct_materials", "ct_default_material"}}
    runtime = {
        "format_version": 3,
        "config": runtime_config,
        "plan": validated.plan.to_dict(),
        "warnings": warnings,
        "machine_model": model,
        "ct_mhd_path": str(ct_path),
        "verification_rtplan_path": str(verification_plan) if verification_plan else None,
        "dose_reference_rtplan_path": str(dose_reference_plan) if dose_reference_plan else None,
        "ct_series_instance_uid": str(ct.SeriesInstanceUID),
        "ct_study_instance_uid": str(ct.StudyInstanceUID),
        "grid": grid.to_dict(),
        "isocenter_lps_mm": list(validated.iso),
        "fractions_in_export": validated.fractions,
        "gate_image_center_translation_mm": list(translation),
        "beam_jobs": beam_jobs,
        **patient_geometry,
    }
    runtime_path = out / "runtime_job.json"
    runtime_path.write_text(json.dumps(runtime, indent=2), encoding="utf-8")
    config.save(out / "job_config.json")
    return runtime_path

