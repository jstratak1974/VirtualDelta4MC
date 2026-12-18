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

    patient = sim.add_volume("Image", "phantom")
    patient.image = runtime["ct_mhd_path"]
    patient.mother = "world"
    patient.material = str(model.get("ct_default_material", "G4_AIR"))
    patient.voxel_materials = [list(x) for x in model["ct_materials"]]
    patient.rotation = LPS_TO_IEC
    patient.translation = (LPS_TO_IEC @ np.asarray(runtime["gate_image_center_translation_mm"])) * mm

    sim.physics_manager.physics_list_name = str(model.get("physics_list", "G4EmStandardPhysics_option3"))
    sim.physics_manager.set_production_cut("world", "all", float(model.get("world_cut_mm", 10.0)) * mm)
    sim.physics_manager.set_production_cut("phantom", "all", float(model.get("phantom_cut_mm", 1.0)) * mm)
    splitting = int(model.get("bremsstrahlung_splitting_factor", 1))
    if splitting > 1:
        versa.enable_brem_splitting(sim, linac_name, splitting_factor=splitting)

    dose = sim.add_actor("DoseActor", "dose")
    dose.attached_to = patient.name
    dose.size = [int(x) for x in grid["size_xyz"]]
    dose.spacing = [float(x) * mm for x in grid["spacing_xyz_mm"]]
    dose.output_coordinate_system = "attached_to_image"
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

