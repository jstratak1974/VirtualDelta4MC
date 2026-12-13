from __future__ import annotations

from pathlib import Path
from typing import Iterable
import math
import numpy as np

from .models import BeamSummary, PlanSummary


def _require_pydicom():
    try:
        import pydicom
    except ImportError as exc:
        raise RuntimeError("pydicom is required: pip install pydicom") from exc
    return pydicom


def _fraction_metersets(ds) -> dict[int, float]:
    result: dict[int, float] = {}
    for fg in getattr(ds, "FractionGroupSequence", []):
        for item in getattr(fg, "ReferencedBeamSequence", []):
            if hasattr(item, "ReferencedBeamNumber") and hasattr(item, "BeamMeterset"):
                result[int(item.ReferencedBeamNumber)] = float(item.BeamMeterset)
    return result


def _device_positions(cp, previous: dict[str, list[float]]) -> dict[str, list[float]]:
    current = {k: list(v) for k, v in previous.items()}
    for device in getattr(cp, "BeamLimitingDevicePositionSequence", []):
        current[str(device.RTBeamLimitingDeviceType)] = [float(x) for x in device.LeafJawPositions]
    return current


def _angle_midpoint(start: float, end: float, direction: str) -> float:
    if not math.isfinite(start) or not math.isfinite(end):
        raise ValueError("Non-finite RTPLAN angle")
    if direction == "CW":
        delta = (end - start) % 360 or 360
    elif direction == "CC":
        delta = -((start - end) % 360 or 360)
    elif direction == "NONE" and abs(math.remainder(end - start, 360)) < 1e-6:
        delta = 0
    else:
        raise ValueError(f"Inconsistent RTPLAN rotation {start:g} → {end:g}° ({direction})")
    return (start + delta / 2) % 360


def transport_parameters(path: str | Path, beam_mu: float) -> dict[str, np.ndarray]:
    """Translate a one-beam RTPLAN into OpenGATE Versa midpoint states."""
    plan = _require_pydicom().dcmread(str(path), stop_before_pixels=True)
    beam, = plan.BeamSequence
    return _transport_parameters(beam, beam_mu)


def _transport_parameters(beam, beam_mu: float) -> dict[str, np.ndarray]:
    control_points = beam.ControlPointSequence
    weights = np.array([cp.CumulativeMetersetWeight for cp in control_points], dtype=float)
    final_weight = float(beam.FinalCumulativeMetersetWeight)
    if (len(weights) < 2 or not np.all(np.isfinite(weights)) or
            not math.isfinite(final_weight) or final_weight <= 0 or
            not math.isclose(weights[0], 0, abs_tol=1e-8) or
            not math.isclose(weights[-1], final_weight, rel_tol=1e-6) or
            np.any(np.diff(weights) < 0)):
        raise ValueError(f"Beam {beam.BeamNumber}: invalid cumulative meterset weights")
    if not math.isfinite(beam_mu) or beam_mu <= 0:
        raise ValueError(f"Beam {beam.BeamNumber}: invalid MU")
    if getattr(beam, "PrimaryDosimeterUnit", "MU") != "MU":
        raise ValueError(f"Beam {beam.BeamNumber}: only MU-based metersets are supported")

    states = []
    positions = {}
    settings = {
        "GantryAngle": None, "GantryRotationDirection": "NONE",
        "BeamLimitingDeviceAngle": None, "BeamLimitingDeviceRotationDirection": "NONE",
        "PatientSupportAngle": 0, "GantryPitchAngle": 0,
        "TableTopPitchAngle": 0, "TableTopRollAngle": 0, "TableTopEccentricAngle": 0,
    }
    for cp in control_points:
        positions = _device_positions(cp, positions)
        settings = {name: getattr(cp, name, value) for name, value in settings.items()}
        tilt_keys = ("PatientSupportAngle", "GantryPitchAngle", "TableTopPitchAngle",
                     "TableTopRollAngle", "TableTopEccentricAngle")
        for key in tilt_keys:
            if not math.isclose(float(settings[key] or 0) % 360, 0, abs_tol=1e-6):
                raise ValueError(f"Beam {beam.BeamNumber}: {key} is outside the coplanar model")
        leaves = np.asarray(positions.get("MLCX", []))
        jaws = np.asarray(positions.get("ASYMY", positions.get("Y", [])))
        if (leaves.shape != (160,) or jaws.shape != (2,) or
                not np.isfinite(leaves).all() or not np.isfinite(jaws).all()):
            raise ValueError(f"Beam {beam.BeamNumber}: expected 160 MLCX positions and a finite Y jaw pair")
        if settings["GantryAngle"] is None or settings["BeamLimitingDeviceAngle"] is None:
            raise ValueError(f"Beam {beam.BeamNumber}: initial gantry or collimator angle is missing")
        states.append((positions, settings))

    intervals_mu = np.diff(weights) * (beam_mu / final_weight)
    parameters = {key: [] for key in ("weight", "leaves", "jaws 1", "jaws 2", "gantry angle", "collimation angle")}
    for i, mu in enumerate(intervals_mu):
        if mu == 0:
            continue
        before, first = states[i]
        after, last = states[i + 1]
        parameters["weight"].append(mu)
        parameters["leaves"].append(0.5 * (np.asarray(before["MLCX"]) + np.asarray(after["MLCX"])))
        jaw_midpoint = 0.5 * (np.asarray(before.get("ASYMY", before.get("Y"))) +
                              np.asarray(after.get("ASYMY", after.get("Y"))))
        parameters["jaws 1"].append(jaw_midpoint[0])
        parameters["jaws 2"].append(jaw_midpoint[1])
        parameters["gantry angle"].append(_angle_midpoint(
            float(first["GantryAngle"]), float(last["GantryAngle"]), first["GantryRotationDirection"]))
        parameters["collimation angle"].append(_angle_midpoint(
            float(first["BeamLimitingDeviceAngle"]), float(last["BeamLimitingDeviceAngle"]),
            first["BeamLimitingDeviceRotationDirection"]))
    return {key: np.asarray(values) for key, values in parameters.items()}


def inspect_rtplan(path: str | Path) -> PlanSummary:
    pydicom = _require_pydicom()
    ds = pydicom.dcmread(str(path), stop_before_pixels=True)
    if str(getattr(ds, "Modality", "")) != "RTPLAN":
        raise ValueError(f"Expected RTPLAN, found {getattr(ds, 'Modality', 'unknown')}")
    mu_by_beam = _fraction_metersets(ds)
    summary = PlanSummary(
        label=str(getattr(ds, "RTPlanLabel", Path(path).stem)),
        sop_instance_uid=str(getattr(ds, "SOPInstanceUID", "")),
        frame_of_reference_uid=str(getattr(ds, "FrameOfReferenceUID", "")) or None,
        patient_id=str(getattr(ds, "PatientID", "")),
    )
    for beam in getattr(ds, "BeamSequence", []):
        cps = list(getattr(beam, "ControlPointSequence", []))
        if len(cps) < 2:
            summary.warnings.append(f"Beam {beam.BeamNumber}: fewer than two control points")
            continue
        first, last = cps[0], cps[-1]
        iso = tuple(float(v) for v in getattr(first, "IsocenterPosition", (math.nan,) * 3))
        device_defs = list(getattr(beam, "BeamLimitingDeviceSequence", []))
        mlc_pairs = next((int(x.NumberOfLeafJawPairs) for x in device_defs if str(x.RTBeamLimitingDeviceType).startswith("MLC")), 0)
        final_weight = float(getattr(beam, "FinalCumulativeMetersetWeight", getattr(last, "CumulativeMetersetWeight", 1.0)))
        bnum = int(beam.BeamNumber)
        summary.beams.append(BeamSummary(
            number=bnum,
            name=str(getattr(beam, "BeamName", f"Beam {bnum}")),
            radiation_type=str(getattr(beam, "RadiationType", "")),
            beam_type=str(getattr(beam, "BeamType", "")),
            treatment_delivery_type=str(getattr(beam, "TreatmentDeliveryType", "")),
            machine_name=str(getattr(beam, "TreatmentMachineName", "")),
            sad_mm=float(getattr(beam, "SourceAxisDistance", 1000.0)),
            control_points=len(cps),
            beam_meterset_mu=float(mu_by_beam.get(bnum, 0.0)),
            final_cumulative_weight=final_weight,
            isocenter_lps_mm=iso,
            gantry_start_deg=float(getattr(first, "GantryAngle", 0.0)),
            gantry_stop_deg=float(getattr(last, "GantryAngle", getattr(first, "GantryAngle", 0.0))),
            collimator_deg=float(getattr(first, "BeamLimitingDeviceAngle", 0.0)),
            couch_deg=float(getattr(first, "PatientSupportAngle", 0.0)),
            mlc_leaf_pairs=mlc_pairs,
        ))
        weights = [float(getattr(cp, "CumulativeMetersetWeight", 0.0)) for cp in cps]
        if any(b < a for a, b in zip(weights, weights[1:])):
            summary.warnings.append(f"Beam {bnum}: cumulative meterset weights are not monotonic")
        if abs(weights[0]) > 1e-6:
            summary.warnings.append(f"Beam {bnum}: first cumulative meterset weight is not zero")
        if final_weight <= 0:
            summary.warnings.append(f"Beam {bnum}: invalid final cumulative meterset weight")
        if bnum not in mu_by_beam:
            summary.warnings.append(f"Beam {bnum}: BeamMeterset is absent from FractionGroupSequence")
    if not summary.beams:
        summary.warnings.append("No calculable photon beams were found")
    return summary


def selected_beam_numbers(plan: PlanSummary, requested: Iterable[int] | None) -> list[int]:
    available = {b.number for b in plan.beams if b.radiation_type.upper() == "PHOTON"}
    if requested is None:
        return sorted(available)
    selected = [int(x) for x in requested]
    if len(set(selected)) != len(selected):
        raise ValueError("Beam selection contains duplicate numbers")
    missing = set(selected) - available
    if missing:
        raise ValueError(f"Requested beam numbers not present as photon beams: {sorted(missing)}")
    return selected

