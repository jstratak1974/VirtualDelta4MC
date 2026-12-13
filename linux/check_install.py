"""Verify the installed Python and Gate runtime with a transport check."""

from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
import sys


def main() -> None:
    if sys.implementation.name != "cpython" or sys.version_info[:2] != (3, 12):
        raise RuntimeError(f"The Linux environment requires CPython 3.12, found {sys.version}")

    expected_gate_version = "10.0.2"
    for package in ("opengate", "opengate-core"):
        installed = version(package)
        if installed != expected_gate_version:
            raise RuntimeError(f"Expected {package} {expected_gate_version}, found {installed}")

    print(f"VirtualDelta4MC {version('virtualdelta4mc')}, OpenGATE {expected_gate_version}", flush=True)
    print("Initializing Geant4 data and testing transport…", flush=True)
    import opengate as gate
    from opengate.contrib.linacs import dicomrtplan, elektaversa

    # The linac imports are needed by the VMAT runner. The air-world check
    # verifies transport and data initialization independently of its geometry.
    if not callable(dicomrtplan.read) or not callable(elektaversa.add_linac):
        raise RuntimeError("The installed OpenGATE linac contribution is incomplete")

    with TemporaryDirectory(prefix="vdelta-gate-check-") as directory:
        sim = gate.Simulation()
        sim.output_dir = Path(directory)
        sim.visu = False
        sim.number_of_threads = 1
        sim.random_seed = 420319
        sim.world.size = [100 * gate.g4_units.mm] * 3
        sim.world.material = "G4_AIR"
        sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option3"
        source = sim.add_source("GenericSource", "installation_check")
        source.particle = "gamma"
        source.position.type = "point"
        source.direction.type = "momentum"
        source.direction.momentum = [1, 0, 0]
        source.energy.mono = 1 * gate.g4_units.MeV
        source.n = 16
        stats = sim.add_actor("SimulationStatisticsActor", "stats")
        sim.run()
        if int(stats.counts.events) != 16:
            raise RuntimeError(f"Geant4 transport check expected 16 events, got {stats.counts.events}")
    print("Geant4 transport check passed (16 events).")


if __name__ == "__main__":
    main()
