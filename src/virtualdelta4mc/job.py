from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
import copy
import json
import math
import numpy as np
import yaml

from .ct import prepare_ct, read_ct
from .dicom_dose import _first_ct_dataset, load_tps_reference_rtdose, validate_tps_reference_identity
from .models import JobConfig
from .part10 import normalize_part10, read_rt_dicom
from .rtplan import _transport_parameters, inspect_rtplan, selected_beam_numbers


def load_machine_model(path: str | Path) -> dict:
    model = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    if not isinstance(model, dict):
        raise ValueError("Machine model YAML must contain a mapping")
    required = {"name", "backend", "head_model", "source", "ct_materials"}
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
    out.BeamSequence = Sequence([copy.deepcopy(matches[0])])
    for fg in getattr(out, "FractionGroupSequence", []):
        refs = [x for x in getattr(fg, "ReferencedBeamSequence", []) if int(x.ReferencedBeamNumber) == int(beam_number)]
        fg.ReferencedBeamSequence = Sequence(refs)
        fg.NumberOfBeams = len(refs)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out.save_as(str(output_path), enforce_file_format=True)
    return output_path


def validate_job(config: JobConfig) -> list[str]:
    warnings: list[str] = []
    for label, value in (("CT directory", config.ct_directory), ("RTPLAN", config.rtplan_path), ("machine model", config.machine_model_path)):
        if not Path(value).exists():
            raise FileNotFoundError(f"{label} does not exist: {value}")
    if config.reference_rtdose_path and not Path(config.reference_rtdose_path).exists():
        raise FileNotFoundError(f"Reference RTDOSE does not exist: {config.reference_rtdose_path}")
    plan = inspect_rtplan(config.rtplan_path)
    ct_image, ct_frame_uid, ct_series_uid = read_ct(config.ct_directory)
    phantom_ct = _first_ct_dataset(config.ct_directory, ct_series_uid)
    input_plan = read_rt_dicom(config.rtplan_path, "RTPLAN", stop_before_pixels=True)
    if not ct_frame_uid or not phantom_ct.get("StudyInstanceUID"):
        raise ValueError("The phantom CT must identify its Study and Frame of Reference")
    if phantom_ct.get("PatientPosition") not in (None, "", "HFS"):
        raise ValueError("This backend supports the head-first supine (HFS) CT-to-IEC convention")
    if not phantom_ct.get("PatientPosition"):
        warnings.append("Phantom CT PatientPosition is absent. The geometry assumes HFS.")
    if any(setup.get("PatientPosition") not in (None, "", "HFS") for setup in input_plan.get("PatientSetupSequence", [])):
        raise ValueError("This backend supports head-first supine (HFS) plans")
    phantom_rtstruct = _read_phantom_rtstruct(config.phantom_rtstruct_path, phantom_ct) if config.phantom_rtstruct_path else None
    selected = selected_beam_numbers(plan, config.beam_numbers)
    beams = [b for b in plan.beams if b.number in selected]
    if not beams:
        raise ValueError("No selected photon treatment beams")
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
        raise ValueError("The phantom isocentre must contain three finite LPS coordinates")
    continuous_index = ct_image.TransformPhysicalPointToContinuousIndex(selected_iso)
    size = ct_image.GetSize()
    if any(v < -0.5 or v > n - 0.5 for v, n in zip(continuous_index, size)):
        raise ValueError(f"The selected phantom isocentre {selected_iso} lies outside the CT volume")
    if config.reference_rtdose_path:
        _, _, reference = load_tps_reference_rtdose(config.reference_rtdose_path)
        if not _phantom_plan_matches(input_plan, phantom_ct):
            raise ValueError("Select the TPS verification RTPLAN and RTDOSE for this phantom CT")
        if phantom_rtstruct is not None and phantom_rtstruct.SOPInstanceUID != input_plan.ReferencedStructureSetSequence[0].ReferencedSOPInstanceUID:
            raise ValueError("The phantom RTSTRUCT UID does not match the TPS verification RTPLAN reference")
        if math.dist(selected_iso, reference_iso) > 0.01:
            raise ValueError("The phantom isocentre must match the TPS verification RTPLAN when comparing dose")
        group_beams = {int(ref.ReferencedBeamNumber) for ref in group.ReferencedBeamSequence if float(ref.get("BeamMeterset", 0)) > 0}
        if int(group.get("NumberOfFractionsPlanned", 0)) != 1 or set(selected) != group_beams:
            raise ValueError("For PLAN dose comparison use all treatment beams from a TPS phantom plan for one delivery")
        validate_tps_reference_identity(reference, input_plan.SOPInstanceUID, phantom_ct.StudyInstanceUID, ct_frame_uid)
    warnings.extend(plan.warnings)
    model = load_machine_model(config.machine_model_path)
    expected_pairs = int(model.get("mlc_leaf_pairs", 80))
    for b in beams:
        if b.mlc_leaf_pairs != expected_pairs:
            raise ValueError(f"Beam {b.number} has {b.mlc_leaf_pairs} MLC pairs; model expects {expected_pairs}")
        source_beam = next(beam for beam in input_plan.BeamSequence if beam.BeamNumber == b.number)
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
    return warnings


def prepare_job(config: JobConfig) -> Path:
    warnings = validate_job(config)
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

    plan = inspect_rtplan(input_plan_path)
    selected = selected_beam_numbers(plan, config.beam_numbers)
    beams = [b for b in plan.beams if b.number in selected]
    iso = tuple(config.phantom_isocenter_lps_mm or beams[0].isocenter_lps_mm)
    ct_path, grid, translation = prepare_ct(config.ct_directory, out / "prepared", iso)
    ct_series_uid = json.loads((out / "prepared" / "ct_geometry.json").read_text())["series_instance_uid"]
    phantom_ct = _first_ct_dataset(config.ct_directory, ct_series_uid)
    input_plan = _pydicom().dcmread(input_plan_path, stop_before_pixels=True)
    phantom_rtstruct = _read_phantom_rtstruct(config.phantom_rtstruct_path, phantom_ct) if config.phantom_rtstruct_path else None
    model = load_machine_model(config.machine_model_path)
    verification_plan = derive_verification_plan(
        input_plan_path, selected, iso, grid.frame_of_reference_uid,
        out / "prepared" / "VirtualDelta4MC_Verification_RTPlan.dcm",
        phantom_ct=phantom_ct, phantom_rtstruct=phantom_rtstruct,
    )
    if input_dose_path is not None:
        dose_reference_plan = input_plan_path
    elif phantom_rtstruct is not None or _phantom_plan_matches(input_plan, phantom_ct):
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
        plan_path = split_rtplan_by_beam(verification_plan, beam.number, beam_dir / "rtplan_single_beam.dcm")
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
    runtime = {
        "format_version": 2,
        "config": runtime_config,
        "plan": plan.to_dict(),
        "warnings": warnings,
        "machine_model": model,
        "ct_mhd_path": str(ct_path),
        "verification_rtplan_path": str(verification_plan),
        "dose_reference_rtplan_path": str(dose_reference_plan) if dose_reference_plan else None,
        "ct_series_instance_uid": ct_series_uid,
        "ct_study_instance_uid": str(phantom_ct.StudyInstanceUID),
        "grid": grid.to_dict(),
        "isocenter_lps_mm": list(iso),
        "gate_image_center_translation_mm": list(translation),
        "beam_jobs": beam_jobs,
    }
    runtime_path = out / "runtime_job.json"
    runtime_path.write_text(json.dumps(runtime, indent=2), encoding="utf-8")
    config.save(out / "job_config.json")
    return runtime_path

