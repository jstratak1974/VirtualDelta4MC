from __future__ import annotations

from hashlib import sha256
from pathlib import Path
import json
import sys
import numpy as np

from virtualdelta4mc.rtplan import transport_parameters

# HFS with a zero couch angle. This is the LPS-to-IEC rotation used by
# the pinned OpenGATE Versa head contribution. Dose files stay in LPS.
LPS_TO_IEC = np.array([[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]])
DELTA4_WATER_MATERIAL = "Delta4_Water_RED114"
DELTA4_WATER_RED = 1.14


def _material_at_density(sim, name, base, density):
    import opengate_core as g4

    material = g4.G4Material(
        name, density, 1, base.GetState(), base.GetTemperature(), base.GetPressure(),
    )
    material.AddMaterial(base, 1.0)
    material.GetIonisation().SetMeanExcitationEnergy(
        base.GetIonisation().GetMeanExcitationEnergy()
    )
    sim.volume_manager.material_database.g4_materials[name] = material
    return material


def _register_delta4_water(sim, g_cm3: float) -> None:
    import opengate_core as g4

    water = g4.G4NistManager.Instance().FindOrBuildMaterial("G4_WATER")
    scaled_water = _material_at_density(sim, DELTA4_WATER_MATERIAL, water, DELTA4_WATER_RED * water.GetDensity())
    red = scaled_water.GetTotNbOfElectPerVolume() / water.GetTotNbOfElectPerVolume()
    if not np.isclose(red, DELTA4_WATER_RED, rtol=0.0, atol=1e-12):
        raise RuntimeError(f"Delta4 water material has unexpected relative electron density {red:.12g}")

    print(
        f"Phantom material {DELTA4_WATER_MATERIAL}, "
        f"density {scaled_water.GetDensity() / g_cm3:.6f} g/cm3, RED {red:.6f}",
        flush=True,
    )


def _register_patient_materials(sim, calibration: dict, g_cm3: float) -> tuple[list, list]:
    import opengate_core as g4

    nist = g4.G4NistManager.Instance()
    water = nist.FindOrBuildMaterial("G4_WATER")
    water_electrons = water.GetTotNbOfElectPerVolume()
    is_red = calibration["curve_quantity"] == "red"
    intervals, audit = [], []
    for row in calibration["used_material_bins"]:
        base = nist.FindOrBuildMaterial(row["base_material"])
        if base is None:
            raise ValueError(f"Unknown Geant4 NIST tissue material {row['base_material']!r} in the CT calibration")
        requested = row["curve_value"]
        if requested == 0:
            material = base  # A zero-valued air bin uses standard Geant4 air.
            name = row["base_material"]
        else:
            if is_red:
                # The electron density per mass is a property of the base composition.
                base_electrons_per_mass = base.GetTotNbOfElectPerVolume() / base.GetDensity()
                density = requested * water_electrons / base_electrons_per_mass
            else:
                density = requested * g_cm3
            name = row["name"]
            material = _material_at_density(sim, name, base, density)
        red = material.GetTotNbOfElectPerVolume() / water_electrons
        mass_density = material.GetDensity() / g_cm3
        actual = red if is_red else mass_density
        if requested > 0 and not np.isclose(actual, requested, rtol=1e-10, atol=1e-12):
            raise RuntimeError(f"Geant4 material {name} has unexpected CT calibration value {actual:.12g}")
        label = row["label"]
        intervals.append([label - 0.5, label + 0.5, name])
        audit.append({
            "label": label, "material": name, "base_material": row["base_material"],
            "density_g_cm3": mass_density, "red_relative_to_water": red,
            "voxel_count": row["voxel_count"],
        })
    return intervals, audit


def run_beam(runtime_path: str | Path, beam_index: int) -> Path:
    try:
        import opengate as gate
        import opengate.contrib.linacs.elektaversa as versa
    except ImportError as exc:
        raise RuntimeError("Could not import OpenGATE 10.0.2. Run bash build_linux.sh and check the reported cause.") from exc

    runtime_bytes = Path(runtime_path).read_bytes()
    runtime = json.loads(runtime_bytes)
    job = runtime["beam_jobs"][beam_index]
    model = runtime["machine_model"]
    grid = runtime["grid"]
    out = Path(job["output_directory"])
    out.mkdir(parents=True, exist_ok=True)
    manifest_path = out / "simulation_manifest.json"
    manifest_path.unlink(missing_ok=True)
    mm, m = gate.g4_units.mm, gate.g4_units.m
    sim = gate.Simulation()
    sim.output_dir = out
    sim.number_of_threads = int(runtime["config"]["threads"])
    sim.random_seed = int(runtime["config"]["random_seed"]) + beam_index
    sim.progress_bar = sys.stdout.isatty()
    sim.check_volumes_overlap = bool(model.get("check_overlaps", False))
    sim.world.size = [float(model.get("world_size_m", 6.0)) * m] * 3
    sim.world.material = "G4_AIR"

    linac_name = "versa"
    sad = float(job["beam"]["sad_mm"])
    versa.add_linac(sim, linac_name, sad=sad)
    mlc = versa.add_mlc(sim, linac_name)
    jaws = versa.add_jaws(sim, linac_name)
    parameters = transport_parameters(job["rtplan_path"], job["beam"]["beam_meterset_mu"])
    versa.set_time_intervals_from_rtplan(sim, parameters)
    versa.set_linac_head_motion(sim, linac_name, jaws, mlc, parameters, sad=sad)
    source_cfg = model["source"]
    source = versa.add_electron_source(
        sim, linac_name, float(source_cfg.get("energy_mev", 6.4)),
        float(source_cfg.get("sigma_x_mm", 0.47)), float(source_cfg.get("sigma_y_mm", 0.47)),
    )
    intervals = list(sim.run_timing_intervals)
    duration = sum(float(b - a) for a, b in intervals)
    if not np.isfinite(duration) or duration <= 0:
        raise RuntimeError("RT plan produced no positive OpenGATE run duration")
    # elektaversa.add_electron_source initializes n=10 for examples. Dynamic
    # RT-plan delivery must use activity (not both n and activity). OpenGATE's
    # Activity is expressed per Geant4 time unit, as is 1 / duration.
    # OpenGATE 10.0.2 uses this value per worker.
    source.n = 0
    source.activity = float(job["histories"]) / duration / sim.number_of_threads

    patient_mode = runtime["config"].get("mode") == "patient"
    volume = sim.add_volume("Image", "patient" if patient_mode else "phantom")
    volume.mother = "world"
    material_audit = None
    if patient_mode:
        calibration = runtime["patient_ct_materials"]
        volume.image = runtime["patient_material_mhd_path"]
        volume.material = "G4_AIR"
        material_intervals, material_audit = _register_patient_materials(sim, calibration, gate.g4_units.g_cm3)
        volume.voxel_materials = material_intervals
        print(
            f"Patient CT calibration {calibration['calibration_id']} ({calibration['curve_quantity']}), "
            f"{len(material_intervals)} occupied material bins, {runtime['fractions_in_export']} planned fractions",
            flush=True,
        )
    else:
        volume.image = runtime["ct_mhd_path"]
        volume.material = str(model.get("ct_default_material", "G4_AIR"))
        voxel_materials = [list(interval) for interval in model["ct_materials"]]
        if volume.material == DELTA4_WATER_MATERIAL or any(
            interval[2] == DELTA4_WATER_MATERIAL for interval in voxel_materials
        ):
            _register_delta4_water(sim, gate.g4_units.g_cm3)
        volume.voxel_materials = voxel_materials
    volume.rotation = LPS_TO_IEC @ np.asarray(grid["direction"]).reshape(3, 3)
    volume.translation = (LPS_TO_IEC @ np.asarray(runtime["gate_image_center_translation_mm"])) * mm

    sim.physics_manager.physics_list_name = str(model.get("physics_list", "G4EmStandardPhysics_option3"))
    sim.physics_manager.set_production_cut("world", "all", float(model.get("world_cut_mm", 10.0)) * mm)
    sim.physics_manager.set_production_cut(volume.name, "all", float(model.get("phantom_cut_mm", 1.0)) * mm)
    splitting = int(model.get("bremsstrahlung_splitting_factor", 1))
    if splitting > 1:
        versa.enable_brem_splitting(sim, linac_name, splitting_factor=splitting)

    dose = sim.add_actor("DoseActor", "dose")
    dose.attached_to = volume.name
    dose.size = [int(x) for x in grid["size_xyz"]]
    dose.spacing = [float(x) * mm for x in grid["spacing_xyz_mm"]]
    dose.output_coordinate_system = "attached_to_image"
    dose.score_in = "material"
    dose.dose.active = True
    dose.dose.output_filename = "dose.mhd"
    dose.dose_uncertainty.active = True
    dose.dose_uncertainty.output_filename = "dose_uncertainty.mhd"
    stats = sim.add_actor("SimulationStatisticsActor", "stats")
    stats.output_filename = "statistics.txt"
    # The CLI starts a fresh worker for every beam. This worker owns one
    # Geant4 run manager and writes its dose and statistics files directly.
    sim.run()
    actual_histories = int(stats.counts.events)
    if actual_histories <= 0:
        raise RuntimeError(f"Beam {job['beam']['number']} produced zero Geant4 primary events")
    actual = Path(dose.dose.get_output_path())
    if not actual.is_file():
        raise RuntimeError(f"OpenGATE did not write the scored dose image: {actual}")
    manifest = {
        "beam_number": job["beam"]["number"],
        "requested_histories": job["histories"],
        "actual_histories": actual_histories,
        "history_basis": "SimulationStatisticsActor events (one source electron per event)",
        "dose_path": str(actual),
        "runtime_sha256": sha256(runtime_bytes).hexdigest(),
        "run_duration_seconds": duration / gate.g4_units.s,
        "run_timing_intervals": [[float(a), float(b)] for a, b in intervals],
    }
    if material_audit is not None:
        manifest["patient_geant4_materials"] = material_audit
    temporary_path = manifest_path.with_suffix(".tmp")
    temporary_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    temporary_path.replace(manifest_path)
    return actual


def main(argv=None) -> int:
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("runtime_job")
    parser.add_argument("beam_index", type=int)
    args = parser.parse_args(argv)
    print(run_beam(args.runtime_job, args.beam_index))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

