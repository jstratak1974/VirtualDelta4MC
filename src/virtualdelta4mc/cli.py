from __future__ import annotations

from pathlib import Path
import argparse
import json
import os
import signal
import subprocess
import sys

# OpenGATE 10.0.2 can restart Linux entry points as script paths to set up
# its native libraries. Absolute imports also work after that restart.
from virtualdelta4mc.finalize import finalize_job
from virtualdelta4mc.job import prepare_job, validate_job
from virtualdelta4mc.models import JobConfig
from virtualdelta4mc.rtplan import inspect_rtplan


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="virtualdelta4mc", description="VMAT secondary dose calculation on a virtual phantom")
    sub = parser.add_subparsers(dest="command", required=True)
    inspect_p = sub.add_parser("inspect-plan", help="inspect an RTPLAN")
    inspect_p.add_argument("rtplan")
    validate_p = sub.add_parser("validate", help="validate a JSON job configuration")
    validate_p.add_argument("config")
    prepare_p = sub.add_parser("prepare", help="prepare CT and one-beam OpenGATE jobs")
    prepare_p.add_argument("config")
    sim_p = sub.add_parser("simulate", help="run all OpenGATE beam jobs")
    sim_p.add_argument("runtime_job")
    final_p = sub.add_parser("finalize", help="sum dose, write RTDOSE and compare")
    final_p.add_argument("runtime_job")
    run_p = sub.add_parser("run", help="prepare, simulate and finalize")
    run_p.add_argument("config")
    return parser


def _simulate(runtime_path: str | Path) -> None:
    runtime = json.loads(Path(runtime_path).read_text(encoding="utf-8"))
    beam_jobs = runtime["beam_jobs"]
    environment = os.environ.copy()
    if sys.platform.startswith("linux"):
        tunables = environment.get("GLIBC_TUNABLES", "")
        if "glibc.rtld.optional_static_tls=" not in tunables:
            environment["GLIBC_TUNABLES"] = ":".join(filter(None, (tunables, "glibc.rtld.optional_static_tls=2000000")))

    def interrupt(signum, frame):
        raise SystemExit(128 + signum)

    previous = signal.signal(signal.SIGTERM, interrupt)
    try:
        for index, job in enumerate(beam_jobs):
            print(f"Running beam {job['beam']['number']} ({index + 1}/{len(beam_jobs)})", flush=True)
            subprocess.run(
                [sys.executable, "-u", "-m", "virtualdelta4mc.opengate_runner", str(runtime_path), str(index)],
                env=environment, check=True,
            )
    finally:
        signal.signal(signal.SIGTERM, previous)


def main(argv=None) -> int:
    args = _parser().parse_args(argv)
    if args.command == "inspect-plan":
        print(json.dumps(inspect_rtplan(args.rtplan).to_dict(), indent=2))
        return 0
    if args.command == "validate":
        warnings = validate_job(JobConfig.load(args.config))
        print(json.dumps({"valid": True, "warnings": warnings}, indent=2))
        return 0
    if args.command == "prepare":
        print(prepare_job(JobConfig.load(args.config)))
        return 0
    if args.command == "simulate":
        _simulate(args.runtime_job)
        return 0
    if args.command == "finalize":
        print(json.dumps(finalize_job(args.runtime_job), indent=2))
        return 0
    if args.command == "run":
        runtime_path = prepare_job(JobConfig.load(args.config))
        _simulate(runtime_path)
        print(json.dumps(finalize_job(runtime_path), indent=2))
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())

