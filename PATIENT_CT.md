# Patient CT secondary dose calculation

VirtualDelta4MC 0.1.4 transports the original patient VMAT delivery through the planning CT and compares the accumulated Monte Carlo dose with the TPS total-plan dose, when supplied. Casanova Borca et al. used the corresponding patient-geometry workflow in their evaluation of Delta4 Insight, converting HU to mass density and assigning materials voxel by voxel. This implementation uses the OpenGATE Versa HD backend and accepts either an HU-to-RED or an HU-to-mass-density curve. [Casanova Borca et al., Physica Medica 2023](https://doi.org/10.1016/j.ejmp.2023.102528)

## 1. Export the DICOM study

| Input | What to provide |
|---|---|
| Planning CT | The referenced conventional single-frame CT series in a flat folder. The backend supports head-first supine (HFS) CT and a regular rectilinear slice grid. The native LPS grid and orientation are retained. The CT can be oblique if the voxel lattice is regular. |
| RTPLAN | The original patient RT Plan with one photon fraction group, all its treatment beams, positive MU, a common fixed isocentre and a positive planned fraction count. Use the supported flattened 6 MV Elekta Versa HD/Agility head model and a coplanar delivery. |
| RTSTRUCT | The structure set referenced by that RTPLAN. Its CT series and Frame of Reference identify the planning CT. Include the slices referenced by the structure set. |
| TPS RTDOSE | For comparison, export physical dose in Gy with **PLAN** summation for the entire course. It must reference the input plan and share the CT Study and Frame of Reference. Use TPS dose to medium. Transport-only runs can leave this file blank. |
| Linac model YAML | Use the commissioned source and head settings for the beam being tested. Patient mode uses the CT calibration file for patient materials. |
| CT calibration YAML | Provide the calibration for the specific scanner, acquisition and reconstruction protocol, with tissue composition intervals. |

Use the files from the same TPS calculation. A verification plan created on a Delta4 or water phantom belongs in **Virtual / physical phantom** mode. In **Patient planning CT** mode, the application uses the plan isocentre as exported and selects the CT series referenced by the RTSTRUCT. Supported headerless RTPLAN and RTDOSE inputs are prepared automatically as Part 10 copies with the original instance UIDs. Use conventional Part 10 CT and RTSTRUCT exports. For a compressed CT unsupported by the installed pixel decoder, use an uncompressed export. [DICOM CT Module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.2.html) [DICOM RT Dose Module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.3.html)

## 2. Prepare the scanner calibration

1. Copy [ct2ed_synthetic_example.yml](ct_calibrations/ct2ed_synthetic_example.yml) and give it a versioned **calibration_id**. The supplied numbers exercise software and geometry. Use your scanner-specific measurements for patient research.
2. Measure the mean HU of calibration inserts with known relative electron density or mass density using the intended planning CT protocol. Include air, lung-equivalent, adipose/soft tissue, water and bone-equivalent materials covering the expected clinical range. Match the reconstruction kernel and technique and assess size dependence where relevant. [AAPM MPPG 5.b, sections 3.2 and 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC9512346/)
3. Enter ordered rows under **curve** as `[HU, value]`. Use `curve_quantity: red` for electron density divided by the electron density of water. For a mass-density table use `curve_quantity: mass_density_g_cm3` and enter g/cm³. Use increasing HU and nondecreasing values.
4. To import a table from a TPS or spreadsheet, save UTF-8 comma-separated CSV with header `hu,red` or `hu,mass_density_g_cm3`. Replace the entire **curve** block with `curve_csv: your_table.csv`. The CSV location is relative to the YAML file. Maintain one active curve source. Independently validate the calibration with your scanner and inserts.
5. Set **tissues** to the validated lower HU bounds and Geant4 NIST base materials. The first lower bound must equal the first calibration HU. The final material extends up to and includes the highest calibration HU. Confirm the selected composition for each interval, particularly at lung and bone interfaces. A calibration scalar alone cannot identify elemental composition. [Schneider et al., Phys Med Biol 2000](https://doi.org/10.1088/0031-9155/45/2/314) [OpenGATE image volumes](https://opengate-python.readthedocs.io/en/10.0.2/user_guide/user_guide_reference_volumes.html)
6. Set **max_bin_width** to the maximum width in RED or g/cm³. The example uses 0.02. For a sensitivity study, decrease the bin width and repeat the calculation with comparable statistical precision. An optional **scanner_match** block verifies selected scanner and reconstruction attributes. Keep the calibration ID, source tables and commissioning record together.

### Mapping used by Geant4

Pixel values are first converted using each slice's DICOM rescale slope and intercept. Pixel padding is assigned standard Geant4 air. The preparation step reports any non-padding HU outside the supplied calibration range and stops. Review the CT and calibration if this occurs, particularly when the dataset contains high-density implants or reaches the scanner's HU ceiling.

Within the range, linear interpolation gives the requested RED or mass density. Each density bin is confined to one tissue composition and one linear calibration segment. The midpoint value represents the bin. For a positive RED value \(r\), the mass density used for the chosen composition \(m\) is

\[
\rho_m = r\,\frac{n_{e,w}}{(n_e / \rho)_{m,\mathrm{base}}},
\]

where \(n_{e,w}\) is the Geant4 standard-water electron density and \((n_e/\rho)_{m,\mathrm{base}}\) is the electron density per unit mass of the selected NIST material. The code creates a Geant4 material with the base composition at that mass density and checks its resulting RED. For mass-density input it uses the binned mass density directly and reports the resulting RED. A zero-valued air bin uses standard Geant4 air.

The prepared CT has direction matrix \(U\) in LPS coordinates, physical centre \(\mathbf c\), and plan isocentre \(\mathbf p\). The Geant4 image volume is rotated by \(R_{\rm LPS\to IEC} U\) and its centre is translated by \(R_{\rm LPS\to IEC}(\mathbf c-\mathbf p)\). The output dose stays on the native CT lattice in LPS.

## 3. Run a patient calculation

1. Launch `bash run_linux.sh` and choose **Patient planning CT** in **Inputs**.
2. Select the CT directory, original RTPLAN, its RTSTRUCT, CT calibration YAML, linac YAML, and an output directory. Supply the original TPS RTDOSE to calculate gamma.
3. The application reads the TPS dose deposition medium if the RTDOSE exports it. If that field is absent, confirm **TPS dose to medium** after checking the TPS calculation settings. In the CLI job this confirmation is `"reference_dose_medium": "medium"`. A dose-to-water export is incompatible with the current patient comparison.
4. In **Run and log**, inspect the plan, then select **Validate + prepare**. Review the fraction count, warnings, CT geometry, HU range and the material audit in `prepared/ct_calibration.json`. View `prepared/patient_ct_lps.mhd` and `prepared/patient_material_index_lps.mhd` with their data files. Check body, lung, bone and supports against the intended model before transport. Treatment bolus referenced by the plan and DICOM-declared ROI density overrides are outside the current model. A TPS-only density or couch assignment needs a separately validated representation.
5. Use a low-history pilot to check coordinates and score locations. Run **Run complete calculation** after setting the intended histories and gamma criteria. Start with a moderate interpolation fraction for patient-sized grids and check numerical convergence when increasing it. Review per-beam uncertainty and refine the history count for the final calculation.

For the CLI, copy [patient_ct_job.example.json](examples/patient_ct_job.example.json), replace its input paths and use the Linux launcher.

```bash
bash run_linux.sh --cli validate patient_job.json
bash run_linux.sh --cli run patient_job.json
```

### Dose scale and fraction count

Set **source_particles_per_mu** in the machine model to the commissioned positive number obtained from reference dosimetry for that exact head, source, transport and variance-reduction configuration. For beam \(b\) with raw scored dose \(d_b\), actual source count \(n_b\), meterset per fraction \(MU_b\) and planned fractions \(N_f\), the course dose on the planning anatomy is

\[
D_{\rm course}(\mathbf x)=N_f \sum_b d_b(\mathbf x)\,\frac{MU_b\,k_{\rm primaries/MU}}{n_b}.
\]

The per-beam transport simulates the delivery pattern of one fraction. The course accumulation applies the same planned delivery to the same planning anatomy for each fraction. Outputs with a commissioned scale are in **GY**. With **source_particles_per_mu: null** the output is **RELATIVE**. Relative comparison fits one gain to eligible positive MC samples where TPS dose is at least 20% of its maximum. It evaluates distribution shape and can absorb a uniform output difference. For absolute-reference measurements and the linac model, see [METHOD.md](METHOD.md).

## 4. Review the outputs

| Output | Location and interpretation |
|---|---|
| Geometric registration | **prepared/ct_geometry.json** records the original series, native LPS grid, plan isocentre and translation. The prepared CT and dose are on that grid. |
| Calibration audit | **prepared/ct_calibration.json** records curve knots, tissue intervals, HU limits, counted pixel padding, source hashes and occupied bin labels. Each beam manifest adds the actual Geant4 density and RED for each material. |
| Monte Carlo RTDOSE | **VirtualDelta4MC_RTDose.dcm** references the original patient RTPLAN and uses PLAN summation and the dose-to-medium tag. The display dose is also available as **mc_dose_lps.mhd** with its RAW file. |
| Comparison | **report.html**, **summary.json**, **comparison_metrics.npz** and the metric MHD/RAW files. Gamma, signed minimizing dose difference, minimizing distance, and signed same-point dose difference use the native TPS dose grid. |

Check dose medium, units, fraction count, beam MU and coverage before interpreting gamma. Use the same-point signed map and profiles to investigate a dose bias or geometric shift. The minimizing dose and distance are evaluated at the point that minimizes gamma. Inspect the evaluated mask and the search-limited count alongside the pass rate. Open each MHD header with its paired RAW or ZRAW data file in the same folder.

## 5. Verify the calculation before clinical use

1. **CT materials and coordinates.** Verify calibration insert HU and recovered density values. Use an asymmetric CT setup to confirm axes, isocentre, gantry direction and beam/aperture positions across the range to be used. Repeat CT-specific checks when the scanner, tube voltage or reconstruction protocol changes.
2. **Water reference.** Commission the head in a reference water geometry with corrected chamber dose per MU and the same Geant4 source and transport settings. Check measured depth-dose, profiles and output factors over representative static and modulated fields. [IAEA TRS 398 Rev. 1](https://www.iaea.org/publications/15048/absorbed-dose-determination-in-external-beam-radiotherapy)
3. **Heterogeneous transport.** Independently measure fields traversing lung- and bone-equivalent slabs. Compare the measured and calculated profiles and dose at defined depths, accounting for the detector volume and measurement conditions. Review transport production cuts, density binning and history-count sensitivity. [AAPM MPPG 5.b, section 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC9512346/)
4. **Dynamic end to end.** Verify independent VMAT cases representative of the clinical beam complexity and anatomical sites. Compare absolute point dose and measured distributions on appropriate phantoms, then compare patient CT calculations with the TPS using matched dose convention and fraction count. Establish local decision criteria and record their basis.
5. **Current scope.** The app evaluates a static planning CT for one coplanar photon fraction group. Select cases with the supported Versa HD/Agility beam model and calibrated CT materials. Review motion, truncation, metal artefacts, external supports and density changes as part of case selection. The research implementation requires local commissioning and physical end-to-end testing before it can inform clinical workflow.

## 6. Run the synthetic software check

Build with **--test**, then create the included heterogeneous test study in a new case directory. The CT has an oblique native grid, air, lung, fat, soft tissue and bone. The plan has two short arcs and five planned fractions.

```bash
(set -euo pipefail
case_dir=$(mktemp -d "$PWD/patient_smoke.XXXXXX")
./.venv-linux312/bin/python tests/test_patient_ct.py "$case_dir"
bash run_linux.sh --cli validate "$case_dir/patient_job.json"
bash run_linux.sh --cli run "$case_dir/patient_job.json" 2>&1 | tee "$case_dir/run.log"
printf 'Open %s/result/report.html\n' "$case_dir")
```

Check that the report identifies patient geometry, five fractions, the synthetic calibration, relative dose, two beams, and four voxel metric maps. The artificial uniform TPS dose can produce a very low gamma passing rate. This test exercises the software path and dose metadata, with dosimetric accuracy assessed separately using measured data.
