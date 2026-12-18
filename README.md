# VirtualDelta4MC 0.1.3

VirtualDelta4MC is a research framework for an independent VMAT dose calculation on a virtual homogeneous phantom. It reads a DICOM CT series and RT Plan, reproduces the dynamic delivery with OpenGATE 10/Geant4, writes a new DICOM RT Dose, and compares it with a TPS RT Dose using interpolated 3-D gamma analysis.

The software is deliberately conservative: the included Elekta Versa HD/Agility model is a **research example**, not a commissioned clinical beam model. Without an absolute calibration, the program operates in clearly labelled relative-QA mode.

## What it does

- validates RTPLAN photon beams, MU, control points, MLC leaf count and isocentre consistency;
- supports a TPS verification plan already in the phantom Frame of Reference, or derives an unapproved phantom verification plan from the patient plan plus an explicitly supplied phantom isocentre;
- converts the phantom CT to an identity-direction LPS voxel grid and preserves the mapping back to DICOM patient coordinates;
- runs one OpenGATE/Geant4 dynamic simulation per beam, with histories allocated in proportion to beam MU;
- scores dose and statistical uncertainty on the CT grid;
- accumulates beams in absolute mode after commissioning, or in labelled relative mode;
- exports a DICOM RTDOSE and an HTML/JSON report;
- calculates 3-D gamma plus voxel-wise minimizing dose-deviation and distance-deviation maps;
- preserves a same-location signed dose-difference map for interpretation.

It does **not** transform a patient RTDOSE into a phantom dose. Dose must be recomputed from the RTPLAN delivery parameters through the phantom geometry.

## Supported backend in version 0.1

- OpenGATE 10 / Geant4
- Elekta Versa HD research head with Agility 160-leaf MLC and backup jaws
- electron source at the target (phase-space and other linac plug-ins are planned)
- homogeneous/water-equivalent virtual phantom material mapping in the supplied example

## Linux build and run

Extract the ZIP into a fresh directory. On Debian or Ubuntu, run the following from the extracted `VirtualDelta4MC_Linux` directory. The system-dependency option installs the shared libraries listed in [linux/apt-packages.txt](linux/apt-packages.txt) using apt.

```bash
bash build_linux.sh --system-deps --test
bash run_linux.sh
```

Use `bash build_linux.sh --test` when the shared libraries are already installed. On another glibc-based 64-bit Linux distribution, install the equivalent OpenGL, GLU and Qt platform libraries with its package manager first. The installation was checked on Linux x86-64.

The build uses `uv` to select CPython 3.12 and creates the isolated `.venv-linux312` environment. It fetches a project-local `uv` if needed. Install requirements include Bash, `curl` or an existing `uv`, and Internet access for the first build. The setup installs VirtualDelta4MC, OpenGATE 10.0.2, the matching OpenGATE core wheel containing Geant4 11.3.0, ITK, and the remaining Python dependencies. The check runs a short Geant4 transport, which initializes the 12 datasets required by the pinned runtime. Reserve at least 6 GB for the environment and downloads. The datasets account for about 2.1 GB once extracted. [OpenGATE installation](https://opengate-python.readthedocs.io/en/10.0.2/user_guide/user_guide_installation.html), [Geant4 datasets](https://geant4.web.cern.ch/download/11.3.0.html), [Python installation with uv](https://docs.astral.sh/uv/concepts/python-versions/).

`--test` also installs pytest and runs the synthetic regression tests. After a successful build, `.venv-linux312/installed-requirements.txt` lists the exact installed versions. The package pins the transport stack in [pyproject.toml](pyproject.toml) and [requirements-opengate.txt](requirements-opengate.txt). The [tested dependency snapshot](linux/requirements-tested-x86_64-py312.txt) records the versions resolved on Linux x86-64.

The launch script uses the built environment directly. An active Python 3.14 environment does not select the interpreter for this release. For the CLI use `bash run_linux.sh --cli --help`. To inspect the installed Gate build and data directory use `bash run_linux.sh --gate-info`.

If dependency or dataset downloads are interrupted, rerun the same build command. For a Qt XCB or OpenGL shared-library error on Debian or Ubuntu, rerun it with `--system-deps`. On a headless machine use the CLI.

## Required inputs

1. A DICOM CT series of the physical or synthetic phantom.
2. A photon VMAT DICOM RTPLAN.
3. A machine-model YAML file.
4. For gamma analysis, export matching TPS verification RTPLAN and phantom RTDOSE objects for one verification delivery.
5. To derive a plan from a patient RTPLAN, provide the phantom isocentre `(x, y, z)` in DICOM LPS millimetres. Select the corresponding phantom RTSTRUCT when a DICOM RTDOSE export is needed.

Load one intended CT series in a head-first supine (HFS) orientation. The comparison RTDOSE must declare `DoseUnits=GY` and `DoseSummationType=PLAN`, link to the selected one-delivery TPS verification RTPLAN, and share the phantom Study and Frame of Reference. Compare all delivery beams covered by that dose.

## Quick workflow

1. Select the YAML for your phantom. The package includes a Versa HD 6 MV example and [the RED 1.14 Delta4 model](machine_models/elekta_versa_delta4_red114_dosimetry.yml) with comments for relative and absolute dosimetry.
2. Start the GUI and select CT, RTPLAN, optional TPS RTDOSE, machine model and output directory.
3. If CT and plan use different Frames of Reference, enter the phantom LPS isocentre and select a matching phantom RTSTRUCT for DICOM export. For TPS comparison, select the TPS verification plan as the input RTPLAN.
4. Inspect the RTPLAN.
5. Run **Validate + prepare** and review every warning.
6. Run a low-history geometry test first, then a statistically adequate calculation.
7. Review `report.html`, the DICOM RTDOSE and `comparison_metrics.npz`.

## Automatic DICOM Part 10 preparation

Select the original TPS RTPLAN and RTDOSE in the GUI or job JSON. **Inspect RTPLAN** and **Validate** can read supported datasets without a file header. **Validate + prepare** and **Run complete calculation** write Part 10 copies into `prepared/part10/` when needed. The prepared job uses those paths. Copies retain the original encoded datasets, SOP Instance UIDs, and dose-to-plan links. Header preparation uses the file's declared transfer syntax or the detected native encoding of a headerless dataset. [DICOM PS3.10](https://dicom.nema.org/medical/dicom/current/output/chtml/part10/chapter_7.html)

The standalone batch command accepts one or more RTPLAN and RTDOSE files.

```bash
bash run_linux.sh --cli part10 "input/RP.dcm" "input/RD.dcm" --output-dir converted
```

The command reports the path for each file and returns a nonzero exit status if a file fails. For an existing Part 10 file it reports the original path. For a converted file it adds a digest to the output name so different exports with the same basename can coexist. An encapsulated dose dataset requires a declared Transfer Syntax UID. If a file fails decoding or SOP checks, re-export the DICOM object from the TPS.

## Command line

```bash
bash run_linux.sh --cli inspect-plan RP.dcm
bash run_linux.sh --cli validate job_config.json
bash run_linux.sh --cli prepare job_config.json
bash run_linux.sh --cli simulate output/runtime_job.json
bash run_linux.sh --cli finalize output/runtime_job.json
```

Or run the full workflow:

```bash
bash run_linux.sh --cli run job_config.json
```

Example configuration:

```json
{
  "ct_directory": "/data/phantom_ct",
  "rtplan_path": "/data/RP_tps_phantom.dcm",
  "reference_rtdose_path": "/data/RD_tps_phantom.dcm",
  "output_directory": "/data/results/case001",
  "machine_model_path": "machine_models/elekta_versa_commissioned.yaml",
  "histories": 100000000,
  "threads": 16,
  "phantom_isocenter_lps_mm": null,
  "phantom_rtstruct_path": null,
  "gamma_dose_percent": 3.0,
  "gamma_distance_mm": 2.0,
  "gamma_threshold_percent": 10.0,
  "gamma_local": false,
  "max_gamma": 2.0,
  "interpolation_fraction": 5
}
```

## Outputs

- `prepared/part10/` — Part 10 copies of the input RTPLAN and RTDOSE when header preparation is needed.
- `prepared/VirtualDelta4MC_Verification_RTPlan.dcm` — derived, unapproved phantom plan;
- `VirtualDelta4MC_RTDose.dcm` — accumulated MC dose on the phantom CT grid when a linked phantom plan is available;
- `mc_dose_lps.mhd/.raw` — floating-point dose grid;
- `comparison_metrics.npz` — aligned dose arrays, gamma and deviation maps on the native TPS grid, plus eligibility, evaluation and search-limit masks;
- `summary.json` — machine-readable results;
- `report.html` — calculation and comparison report;
- `beams/beam_NNN/` — per-beam plans, dose, uncertainty and simulation statistics, plus requested and realized primary counts in each manifest.

### Dose units and calibration

| Calculation mode | DICOM `DoseUnits` | Evaluated array in `comparison_metrics.npz` |
|---|---|---|
| Least-squares fit to TPS | `RELATIVE` | `evaluated_dose_relative` |
| No absolute scale and no TPS reference | `RELATIVE` | No comparison file |
| Absolute calibration candidate (override or particles/MU) | `GY` | `evaluated_dose_gy`, if a TPS reference exists |

In TPS-fitting mode, one relative unit corresponds to one Gy on the TPS reference scale. The comparison archive records `evaluated_dose_units` and `evaluated_dose_basis`. `reference_dose_gy` is the TPS reference. Use `summary.json` for the units and basis of the companion MHD/RAW grid.

`source_particles_per_mu` requires a traceable calibration and a positive Geant4 event count for each beam. The runtime manifest binds each beam result to its prepared job. Prepare the job again to apply changes to selected inputs or model settings. Dose without a valid phantom plan link is available as MHD and a report.

## Release verification

The Linux release uses CPython 3.12 and OpenGATE 10.0.2. The regression suite checks Part 10 preparation, dose-to-plan identity, phantom matching, and RTDOSE export. A synthetic VMAT run checks the path from headerless RTPLAN and RTDOSE inputs through transport, dose export and gamma comparison.

## Safety status

This is not a medical device and has not been validated for patient-specific clinical decision-making. The runner is pinned to the OpenGATE 10.0.2 API used during development; any dependency upgrade requires regression testing. A passing gamma result cannot compensate for an incorrect DICOM coordinate mapping, MLC model, source spectrum, CT calibration or absolute-dose calibration. See [METHOD.md](METHOD.md) for the commissioning and validation protocol.

