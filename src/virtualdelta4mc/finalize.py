from __future__ import annotations

from hashlib import sha256
from pathlib import Path
import html
import json
import numpy as np

from .dicom_dose import (
    _pydicom, load_tps_reference_rtdose, validate_patient_dose_reference, validate_tps_reference_identity, write_rtdose,
)
from .gamma import gamma_3d
from .mhd import read_mhd, write_mhd
from .models import GridGeometry
from .resample import resample_array


def _relative_fit(mc: np.ndarray, reference: np.ndarray, threshold_fraction: float = 0.2) -> float:
    mask = np.isfinite(mc) & np.isfinite(reference) & (reference >= np.nanmax(reference) * threshold_fraction) & (mc > 0)
    if np.count_nonzero(mask) < 10:
        raise ValueError("Too few high-dose voxels for relative normalization")
    denominator = float(np.sum(mc[mask] ** 2))
    if denominator <= 0:
        raise ValueError("Monte Carlo dose is zero in the normalization region")
    return float(np.sum(mc[mask] * reference[mask]) / denominator)


def _html_report(summary: dict) -> str:
    esc = lambda x: html.escape(str(x))
    gamma = summary.get("gamma") or {}
    rows = "".join(f"<tr><th>{esc(k)}</th><td>{esc(v)}</td></tr>" for k, v in gamma.items())
    beams = "".join(
        f"<tr><td>{b['beam_number']}</td><td>{b['mu']:.3f}</td><td>{b['mu_in_exported_dose']:.3f}</td>"
        f"<td>{b['requested_histories']:,}</td>"
        f"<td>{esc(b['actual_histories'] if b['actual_histories'] is not None else 'unavailable')}</td>"
        f"<td>{b['scale']:.8g}</td></tr>"
        for b in summary["beam_scaling"]
    )
    warnings = "".join(f"<li>{esc(w)}</li>" for w in summary.get("warnings", [])) or "<li>None</li>"
    patient_ct = summary.get("patient_ct")
    fractions = summary["fractions_in_export"]
    delivery = "delivery" if fractions == 1 else "deliveries"
    calibration_section = ""
    if patient_ct is not None:
        calibration_section = (
            "<h2>Patient CT calibration</h2>"
            f"<p>Calibration <strong>{esc(patient_ct['calibration_id'])}</strong> "
            f"({esc(patient_ct['curve_quantity'])}), {len(patient_ct['geant4_materials'])} occupied material bins. "
            f"Input HU range {esc(patient_ct['observed_hu_range'])}.</p>"
            f"<p>Local dose to medium. TPS dose convention confirmation "
            f"{esc(patient_ct['reference_medium_source'] or 'unavailable for transport-only runs')}. "
            f"<a href=\"prepared/ct_calibration.json\">Calibration and bin audit</a>.</p>"
        )
    return f"""<!doctype html>
<html><head><meta charset="utf-8"><title>VirtualDelta4MC report</title>
<style>body{{font:15px Arial,sans-serif;max-width:1000px;margin:2rem auto;line-height:1.45}}table{{border-collapse:collapse;width:100%;margin:1rem 0}}th,td{{border:1px solid #bbb;padding:.45rem;text-align:left}}th{{background:#eef2f6}}.warning{{background:#fff3cd;padding:1rem;border-left:5px solid #d39e00}}code{{background:#eee;padding:.15rem .3rem}}</style></head>
<body><h1>VirtualDelta4MC calculation report</h1>
<div class="warning"><strong>Research/commissioning status:</strong> {esc(summary['calculation_status'])}</div>
<h2>Dose construction</h2>
<p>{esc(summary['mode'].capitalize())} geometry. The dose represents {fractions} planned {delivery}.</p>
<table><tr><th>Beam</th><th>MU per delivery</th><th>MU in exported dose</th><th>Requested histories</th><th>Actual histories</th><th>Raw-dose multiplier</th></tr>{beams}</table>
<p>Normalization/calibration mode: <strong>{esc(summary['scaling_mode'])}</strong></p>
<p>Exported MC dose units: <strong>{esc(summary['dicom_dose_units'])}</strong>. {esc(summary['evaluated_dose_basis'])}</p>
{calibration_section}
<h2>3-D comparison</h2><table>{rows}</table>
<h2>Warnings</h2><ul>{warnings}</ul>
<h2>Outputs</h2><p>Monte Carlo RTDOSE: <code>{esc(summary['outputs']['rtdose'] or 'not generated')}</code><br>Metric maps: <code>{esc(summary['outputs'].get('metrics_npz', 'not generated'))}</code></p>
<p>The γ dose and distance maps are the components at the evaluated location that minimized γ. The same-point dose-difference map is also included. A passing result does not validate the linac model; commissioning and end-to-end testing remain mandatory.</p>
</body></html>"""


def finalize_job(runtime_path: str | Path) -> dict:
    runtime_path = Path(runtime_path)
    runtime_bytes = runtime_path.read_bytes()
    runtime = json.loads(runtime_bytes)
    config = runtime["config"]
    model = runtime["machine_model"]
    out = Path(config["output_directory"]).resolve()
    grid = GridGeometry.from_dict(runtime["grid"])
    requires_manifest = runtime.get("format_version", 1) >= 2
    patient = config.get("mode") == "patient"
    fractions = int(runtime["fractions_in_export"]) if patient else 1
    runtime_digest = sha256(runtime_bytes).hexdigest()
    warnings = list(runtime.get("warnings", []))
    override = config.get("absolute_scale_override")
    particles_per_mu = (model.get("absolute_calibration") or {}).get("source_particles_per_mu")
    if patient and (fractions <= 0 or override is not None):
        raise ValueError("Patient dose requires a positive planned fraction count and model-based absolute calibration or relative mode")
    if override is not None and (not np.isfinite(float(override)) or float(override) <= 0):
        raise ValueError("The absolute raw-dose multiplier must be finite and positive")
    if particles_per_mu is not None and override is None and (not np.isfinite(float(particles_per_mu)) or float(particles_per_mu) <= 0):
        raise ValueError("The source particles/MU must be finite and positive")
    geant4_materials = None
    dose = np.zeros(grid.size_xyz[::-1], dtype=np.float64)
    beam_scaling = []
    for beam_job in runtime["beam_jobs"]:
        path = Path(beam_job["dose_mhd_path"])
        beam_number = int(beam_job["beam"]["number"])
        manifest_path = Path(beam_job["output_directory"]) / "simulation_manifest.json"
        count = None
        if manifest_path.exists():
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            if requires_manifest and (manifest["beam_number"] != beam_number or manifest.get("runtime_sha256") != runtime_digest):
                raise ValueError(f"Beam {beam_number} results belong to a different runtime job. Run simulate again.")
            if "actual_histories" in manifest:
                count = int(manifest["actual_histories"])
                if count <= 0:
                    raise ValueError(f"Beam {beam_number} did not record positive actual histories")
            if patient:
                used_materials = manifest.get("patient_geant4_materials")
                if not used_materials or (geant4_materials is not None and geant4_materials != used_materials):
                    raise ValueError("Patient beam manifests need consistent Geant4 CT material audits")
                geant4_materials = used_materials
            path = Path(manifest["dose_path"])
        if count is None and (requires_manifest or (particles_per_mu is not None and override is None)):
            raise ValueError(f"Beam {beam_number} needs actual primary histories. Run simulate with this release.")
        if not path.exists():
            raise FileNotFoundError(f"Missing Monte Carlo dose for beam {beam_number}: {path}")
        array, metadata = read_mhd(path)
        if array.shape != grid.size_xyz[::-1]:
            raise ValueError(f"Beam dose shape {array.shape} differs from CT grid {grid.size_xyz[::-1]}")
        if requires_manifest:
            spacing = np.fromstring(metadata["ElementSpacing"], sep=" ")
            origin = np.fromstring(metadata["Offset"], sep=" ")
            direction = np.fromstring(metadata["TransformMatrix"], sep=" ").reshape(3, 3).T
            if (not np.allclose(spacing, grid.spacing_xyz_mm, atol=1e-5, rtol=0) or
                    not np.allclose(origin, grid.origin_lps_mm, atol=1e-4, rtol=0) or
                    not np.allclose(direction.ravel(), grid.direction, atol=1e-6, rtol=0)):
                raise ValueError(f"Beam {beam_number} dose image does not match the prepared LPS grid")
        if not np.all(np.isfinite(array)) or np.any(array < 0):
            raise ValueError(f"Beam {beam_number} has invalid scored dose values")
        mu = float(beam_job["beam"]["beam_meterset_mu"])
        if override is not None:
            scale = float(override)
        else:
            histories = count if count is not None else int(beam_job["histories"])
            scale = mu * fractions / histories
            if particles_per_mu is not None:
                scale *= float(particles_per_mu)
        # Accumulate one scored beam at a time and limit temporary arrays to a slice.
        for target, raw in zip(dose, array, strict=True):
            target += np.multiply(raw, scale, dtype=np.float64)
        beam_scaling.append({
            "beam_number": beam_number, "mu": mu, "mu_in_exported_dose": mu * fractions,
            "histories": int(beam_job["histories"]), "requested_histories": int(beam_job["histories"]),
            "actual_histories": count, "scale": scale,
        })
        del array

    max_raw = float(np.max(dose))
    if not np.isfinite(max_raw) or max_raw <= 0:
        raise ValueError("The accumulated dose is zero or nonfinite throughout the CT")

    reference = reference_grid = None
    if config.get("reference_rtdose_path"):
        reference, reference_grid, reference_ds = load_tps_reference_rtdose(config["reference_rtdose_path"])
        if grid.frame_of_reference_uid != reference_grid.frame_of_reference_uid:
            raise ValueError("Reference RTDOSE and MC CT use different Frames of Reference")
        if requires_manifest:
            plan = _pydicom().dcmread(runtime["dose_reference_rtplan_path"], stop_before_pixels=True)
            validate_tps_reference_identity(
                reference_ds, plan.SOPInstanceUID, runtime["ct_study_instance_uid"],
                grid.frame_of_reference_uid, patient=patient,
            )
        if patient:
            validate_patient_dose_reference(
                reference_ds, runtime["patient_rtstruct_sop_instance_uid"], fractions, config.get("reference_dose_medium"),
            )

    dose_units = "RELATIVE"
    dose_basis = "MC maximum normalized to 1 (no TPS reference)."
    if override is not None:
        dose_units = "GY"
        dose_basis = "User-supplied absolute scale. Commissioning required."
        scaling_mode = "user absolute raw-dose multiplier"
        calculation_status = "ABSOLUTE CANDIDATE—requires evidence that the supplied multiplier is commissioned for this model."
    elif particles_per_mu is not None:
        dose_units = "GY"
        dose_basis = "Model primaries/MU and actual counts. Commissioning required."
        scaling_mode = "commissioned source particles per MU"
        calculation_status = "ABSOLUTE CANDIDATE—clinical use requires completed commissioning and independent end-to-end validation."
    else:
        if any(beam["actual_histories"] is None for beam in beam_scaling):
            warnings.append("Legacy relative analysis used requested histories for beams with no actual counts.")
        if reference is not None:
            relative_scale = _relative_fit(resample_array(dose, grid, reference_grid, cval=np.nan), reference)
            dose_basis = "Relative TPS fit. One unit equals one Gy on the TPS scale."
            scaling_mode = "relative least-squares fit to TPS dose above 20%"
            calculation_status = "RELATIVE QA ONLY—not an independent absolute-dose or MU check."
        else:
            relative_scale = 1.0 / max_raw
            scaling_mode = "relative normalization to MC maximum = 1"
            calculation_status = "RELATIVE DOSE ONLY—no TPS comparison and no absolute calibration."
        dose *= relative_scale
        for beam in beam_scaling:
            beam["scale"] *= relative_scale
    if patient:
        dose_basis += f" Patient dose to medium over {fractions} planned deliveries."
    write_mhd(out / "mc_dose_lps.mhd", dose, grid.spacing_xyz_mm, grid.origin_lps_mm, grid.direction)
    rtplan_path = runtime.get("dose_reference_rtplan_path", runtime.get("verification_rtplan_path", config["rtplan_path"]))
    rtdose_path = None
    if rtplan_path:
        comment = f"Dose to medium, {fractions} planned deliveries, {dose_units}" if patient else dose_basis
        rtdose_path = write_rtdose(
            out / "VirtualDelta4MC_RTDose.dcm", dose, grid, config["ct_directory"], rtplan_path,
            "VirtualDelta4MC relative/normalized dose" if dose_units == "RELATIVE" else "VirtualDelta4MC dose",
            dose_units=dose_units, dose_comment=comment, ct_series_uid=runtime.get("ct_series_instance_uid"),
            dose_to_medium=patient,
        )
    summary = {
        "mode": "patient" if patient else "phantom",
        "fractions_in_export": fractions,
        "scaling_mode": scaling_mode,
        "calculation_status": calculation_status,
        "dicom_dose_units": dose_units,
        "evaluated_dose_basis": dose_basis,
        "beam_scaling": beam_scaling,
        "warnings": warnings,
        "gamma": None,
        "outputs": {"rtdose": str(rtdose_path) if rtdose_path is not None else None,
                    "dose_mhd": str(out / "mc_dose_lps.mhd")},
    }
    if patient:
        calibration = runtime["patient_ct_materials"]
        summary["patient_ct"] = {
            "calibration_id": calibration["calibration_id"],
            "curve_quantity": calibration["curve_quantity"],
            "source_sha256": calibration["source_sha256"],
            "observed_hu_range": calibration["observed_hu_range"],
            "dose_medium": "DOSE_TO_MEDIUM",
            "reference_medium_source": runtime["patient_reference_medium_source"],
            "geant4_materials": geant4_materials,
            "calibration_audit_path": runtime["patient_calibration_audit_path"],
            "material_index_path": runtime["patient_material_mhd_path"],
        }
    if reference is not None:
        result = gamma_3d(
            reference, reference_grid, dose, grid,
            dose_percent=float(config["gamma_dose_percent"]),
            distance_mm=float(config["gamma_distance_mm"]),
            threshold_percent=float(config["gamma_threshold_percent"]),
            local=bool(config["gamma_local"]),
            max_gamma=float(config["max_gamma"]),
            interpolation_fraction=int(config["interpolation_fraction"]),
        )
        metrics_path = out / "comparison_metrics.npz"
        evaluated_dose_key = "evaluated_dose_relative" if dose_units == "RELATIVE" else "evaluated_dose_gy"
        evaluated_on_reference = resample_array(dose, grid, reference_grid, cval=np.nan)
        np.savez_compressed(
            metrics_path,
            gamma=result.gamma,
            dose_deviation_percent=result.dose_deviation_percent,
            distance_deviation_mm=result.distance_deviation_mm,
            same_point_dose_difference_percent=result.same_point_dose_difference_percent,
            evaluated_mask=result.evaluated_mask,
            eligible_mask=result.eligible_mask,
            search_limited_mask=result.search_limited_mask,
            reference_grid_json=np.asarray(json.dumps(reference_grid.to_dict())),
            reference_dose_gy=reference.astype(np.float32),
            evaluated_dose_units=np.asarray(dose_units),
            evaluated_dose_basis=np.asarray(dose_basis),
            **{evaluated_dose_key: evaluated_on_reference.astype(np.float32)},
        )
        metric_maps = {
            "gamma_map.mhd": result.gamma,
            "minimizing_dose_deviation_percent.mhd": result.dose_deviation_percent,
            "minimizing_distance_deviation_mm.mhd": result.distance_deviation_mm,
            "same_point_dose_difference_percent.mhd": result.same_point_dose_difference_percent,
        }
        for filename, array in metric_maps.items():
            write_mhd(out / filename, array, reference_grid.spacing_xyz_mm, reference_grid.origin_lps_mm, reference_grid.direction)
        summary["outputs"]["metrics_npz"] = str(metrics_path)
        valid = result.evaluated_mask & np.isfinite(result.gamma)
        dose_dev = result.dose_deviation_percent[valid]
        distance_dev = result.distance_deviation_mm[valid]
        same_dev = result.same_point_dose_difference_percent[valid]
        summary["gamma"] = {
            "criteria": f"{config['gamma_dose_percent']}%/{config['gamma_distance_mm']} mm, {'local' if config['gamma_local'] else 'global'}",
            "low-dose threshold": f"{config['gamma_threshold_percent']}%",
            "pass rate (γ≤1)": f"{result.pass_rate_percent:.3f}%",
            "analysis grid": "native TPS RTDOSE grid",
            "eligible points": int(np.count_nonzero(result.eligible_mask)),
            "evaluated points": result.evaluated_points,
            "excluded for insufficient overlap": int(np.count_nonzero(result.eligible_mask & ~valid)),
            "search-limited points": int(np.count_nonzero(result.search_limited_mask)),
            "mean γ": f"{result.mean_gamma:.4f}",
            "95th percentile γ": f"{result.p95_gamma:.4f}",
            "mean minimizing dose deviation": f"{np.mean(dose_dev):.3f}%",
            "95th percentile |minimizing dose deviation|": f"{np.percentile(np.abs(dose_dev), 95):.3f}%",
            "95th percentile minimizing distance": f"{np.percentile(distance_dev, 95):.3f} mm",
            "mean same-point dose difference": f"{np.mean(same_dev):.3f}%",
            "95th percentile |same-point dose difference|": f"{np.percentile(np.abs(same_dev), 95):.3f}%",
            "same-point dose-difference pass rate": f"{100.0 * np.mean(np.abs(same_dev) <= float(config['gamma_dose_percent'])):.3f}%",
            "minimizing-distance pass rate": f"{100.0 * np.mean(distance_dev <= float(config['gamma_distance_mm'])):.3f}%",
            "interpolation fraction": config["interpolation_fraction"],
        }
    else:
        summary["warnings"].append("No reference RTDOSE was supplied; gamma and deviation maps were not calculated.")
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (out / "report.html").write_text(_html_report(summary), encoding="utf-8")
    return summary

