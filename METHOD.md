# Method for VMAT secondary dose calculation in a virtual phantom

The sections below describe the phantom workflow. The [patient CT method and operating guide](PATIENT_CT.md) documents the v0.1.4 workflow for primary planning CT, including RED conversion, fraction scaling, the dose-to-medium convention and the additional commissioning steps.

## 1. Intended purpose and conceptual boundary

The intended calculation is a patient-plan-specific, phantom-based secondary dose calculation. The dynamic delivery described by the patient RTPLAN is applied to a virtual phantom CT, transported with Geant4 through a commissioned linac head, and scored as a 3-D absorbed-dose distribution. A TPS dose independently calculated on the same phantom can then be compared with the Monte Carlo result.

This is analogous to a “virtual Delta4” at the dose-distribution level, but it does not simulate diode electronics or detector response. It represents dose to the CT-derived phantom media. Detector-specific response, angular dependence, volume averaging and sampling geometry would require a separate validated detector-response layer.

A patient RTDOSE is not a suitable source for this calculation. It already contains the TPS solution in patient anatomy and cannot be geometrically morphed into an independent phantom result. The delivery source is the RTPLAN; the patient RTDOSE may be retained only for unrelated patient-dose review.

## 2. Input data and identity checks

### Mandatory

- Phantom CT series, complete and geometrically regular.
- RTPLAN containing photon treatment beams, FractionGroupSequence BeamMeterset values and dynamic control points.
- Machine model matching linac, nominal energy, MLC/jaws, SAD and source type.

### Strongly recommended

- TPS RTDOSE on the same phantom and isocentre.
- TPS-derived verification RTPLAN registered to the phantom CT.
- A case manifest containing plan UID, phantom CT SeriesInstanceUID, machine, energy, calculation date and commissioned model version.

### Rejected or flagged conditions

- non-photon selected beams;
- missing or non-positive beam MU;
- non-monotonic cumulative meterset weights;
- MLC leaf-pair count different from the selected machine model;
- multiple selected isocentres;
- patient and phantom Frames of Reference differ without an explicit phantom isocentre;
- incomplete CT or unsupported nonrigid relationship;
- control points that the machine plug-in cannot reproduce.

## 3. Phantom placement and DICOM coordinates

DICOM patient coordinates use LPS millimetres. A patient plan isocentre belongs to the patient Frame of Reference; the same numerical coordinates have no meaning in an unrelated phantom CT.

Two workflows are valid:

1. **TPS verification plan.** Export a phantom CT, one-delivery verification RTPLAN, and PLAN RTDOSE that share the phantom Study and Frame of Reference. The TPS dose references the selected verification plan. The MC RTDOSE references that same plan.
2. **Derived verification plan.** Provide the patient RTPLAN, phantom isocentre in LPS and a matching RTSTRUCT for DICOM export. The software copies the selected beam delivery and assigns new Series and SOP Instance UIDs, the phantom Study and Frame of Reference, and an unapproved verification status. Without a phantom structure link, the generated plan is a research transport input and the accumulated dose is available in MHD format.

The CT is resampled to an axis-aligned identity-direction LPS grid. If the original image centre is \(\mathbf{c}_{CT}\) and phantom isocentre is \(\mathbf{p}_{iso}\), the image-volume translation in the Geant4 world is

\[
\mathbf{t}_{G4}=R_x(-90^\circ)(\mathbf{c}_{CT}-\mathbf{p}_{iso}).
\]

The same rotation is applied to the image volume for the HFS, zero-couch Versa geometry. The selected isocentre is at the Geant4 origin, about which the linac head rotates. The attached-image dose grid retains LPS orientation for DICOM export.

The resampling step must be tested with visible fiducials and deliberately asymmetric phantoms; a symmetric cylinder alone is insufficient to detect left–right or head–foot errors.

## 4. VMAT control-point interpretation

For legacy RT Beams objects, DICOM defines the meterset at control point \(i\) as

\[
MU_i=MU_{beam}\frac{CMW_i}{FCMW},
\]

where \(CMW_i\) is CumulativeMetersetWeight and \(FCMW\) is FinalCumulativeMetersetWeight. The segment MU between adjacent control points is

\[
\Delta MU_i=MU_{beam}\frac{CMW_{i+1}-CMW_i}{FCMW}.
\]

DICOM records the delivery-device states at the control points. The implementation expands inherited states, uses the angular direction to calculate midpoint positions, and supplies one fixed midpoint state per positive-MU interval to the OpenGATE Versa head. Zero-MU intervals contribute no histories. Agreement depends on reproducing the interpolation and delivery convention of the actual linac and TPS.

For each arc, the following must be preserved and audited:

- beam MU and cumulative meterset sequence;
- gantry angle and rotation direction, including 0° crossing;
- collimator and couch angles;
- X/Y jaw or backup-jaw positions;
- both MLC banks, leaf ordering, sign convention and projection plane;
- SAD, nominal energy, wedge/accessory state and beam-limiting-device definitions.

The application separates beams into one-beam RTPLAN files and runs each in a fresh process. Requested histories are allocated in proportion to beam MU. Each interval duration is proportional to its meterset increment. The OpenGATE event count records realized primaries for beam normalization.

## 5. Monte Carlo transport model

Version 0.1 uses OpenGATE 10, which embeds Geant4 and provides a research Elekta Versa HD model with Agility MLC and backup jaws. The supplied example uses an electron source incident on the target, `G4EmStandardPhysics_option3`, voxelized CT transport and a DoseActor.

The model must be commissioned for the exact clinical beam. Parameters requiring control include:

- mean incident electron energy and energy spread;
- focal-spot size, shape and angular divergence;
- target, primary collimator, flattening filter, monitor chamber and mirror geometry/materials;
- jaw and MLC leaf geometry, rounded tip, tongue-and-groove, transmission and interleaf leakage;
- leaf calibration and DICOM-to-physical leaf position convention;
- physics list, transport cuts, step behavior and variance-reduction settings;
- source reuse/phase-space correlations if a phase-space source is introduced.

Geant4/OpenGATE examples are starting points, not proof of dosimetric accuracy. Model parameters should be version-controlled and cryptographically checksummed in a released clinical build.

## 6. CT-to-material model

For a homogeneous water-equivalent phantom, the initial model assigns exterior air to `G4_AIR` and phantom voxels to `G4_WATER`. This is adequate only if the intended quantity is dose to water in a water-equivalent geometry and the physical phantom composition is acceptably represented.

For heterogeneous or detector phantoms, use a scanner/protocol-specific HU-to-density and material calibration. The mapping should define:

- HU intervals and elemental compositions;
- density interpolation or sufficiently fine density bins;
- treatment couch, inserts, electronics, air gaps and high-density components;
- dose-to-medium versus dose-to-water reporting convention.

The CT calibration is part of the commissioned machine/phantom model, not a generic software default.

## 7. Dose scoring and statistical uncertainty

Dose is scored on the prepared CT grid. Each beam produces dose \(D_b^{raw}(\mathbf{r})\) for \(N_b^{sim}\) actual source events, including histories without phantom deposition. With a commissioned number of source primaries per MU, \(k_{p/MU}\), the absolute beam dose is

\[
D_b(\mathbf{r})=D_b^{raw}(\mathbf{r})\frac{k_{p/MU}\,MU_b}{N_b^{sim}}.
\]

The plan dose is \(D(\mathbf{r})=\sum_b D_b(\mathbf{r})\).

In practice, \(k_{p/MU}\) is obtained from a reference-condition simulation/measurement normalization using the identical source, head, physics and variance-reduction model. A single scale factor is acceptable only after linearity and field/arc independence have been demonstrated.

Without absolute commissioning:

- if a TPS phantom dose exists, the code performs a least-squares fit over voxels above 20% of the TPS maximum and labels the result **relative QA only**;
- without a TPS dose, the MC maximum is normalized to one and no gamma comparison is reported.

Monte Carlo uncertainty should be reported in the clinically evaluated high-dose region. Increase histories until the dose uncertainty is small relative to the gamma dose criterion; as a practical starting target, mean one-sigma uncertainty below about 0.5–1% in the high-dose region is often appropriate, but the institution must justify its own target.

## 8. RTDOSE construction

The accumulated floating-point grid is encoded as unsigned 32-bit Pixel Data. `DoseGridScaling` is chosen so that the maximum dose uses the available integer range. The exported object contains:

- `DoseUnits = RELATIVE` for both TPS-fitted and MC-maximum-normalized results; `GY` only for an absolute calibration candidate (explicit override or machine-model particles per MU). The DICOM dose comment and the JSON/HTML report record the scale basis. TPS fitting retains its numeric scale but is not absolute calibration;
- `DoseType = PHYSICAL`;
- `DoseSummationType = PLAN`;
- ImagePositionPatient, ImageOrientationPatient, PixelSpacing and GridFrameOffsetVector from the prepared grid;
- the phantom FrameOfReferenceUID;
- a reference to the matching TPS verification plan or the derived phantom plan with the phantom RTSTRUCT link.

Before use, round-trip the RTDOSE through the TPS or independent DICOM viewer and verify slice locations, orientation, maximum dose, isocentre and profiles.

## 9. Comparison metrics

Let \(D_r(\mathbf{r})\) be TPS reference dose and \(D_e(\mathbf{r}')\) the evaluated MC dose. The gamma value at reference point \(\mathbf{r}\) is

\[
\gamma(\mathbf{r})=\min_{\mathbf{r}'}\sqrt{
\left(\frac{\|\mathbf{r}'-\mathbf{r}\|}{\Delta d}\right)^2+
\left(\frac{D_e(\mathbf{r}')-D_r(\mathbf{r})}{\Delta D(\mathbf{r})}\right)^2}.
\]

For global gamma, \(\Delta D=p\,D_{r,max}/100\). For local gamma, \(\Delta D(\mathbf{r})=p\,D_r(\mathbf{r})/100\). Points below the configured percentage of maximum reference dose are excluded.

The implementation uses reference voxel centres on the native TPS grid and trilinearly interpolates MC dose at points on a spherical search lattice. It reports evaluated coverage and marks minimizations whose gamma exceeds the spatial search limit. The reported maps are:

- **gamma** — minimized combined index;
- **dose_deviation_percent** — signed dose component at the location that minimized gamma;
- **distance_deviation_mm** — spatial component at that same minimizing location;
- **same_point_dose_difference_percent** — signed interpolated MC–TPS difference at zero spatial displacement.

The minimizing components explain a gamma result but should not be mistaken for independent one-dimensional dose-difference and DTA tests. Gamma criteria, global/local normalization, low-dose threshold, interpolation fraction, search radius and evaluated point count must always accompany a pass rate.

## 10. Commissioning programme

### Stage A — software and geometry

1. Unit-test meterset, coordinate transforms, RTDOSE scaling and gamma on synthetic arrays.
2. Use an asymmetric CT phantom with known fiducials to verify LPS orientation and isocentre.
3. Test cardinal gantry angles, non-zero couch/collimator angles and arcs crossing 0°.
4. Confirm MLC bank identity, sign, leaf ordering, projected positions and jaw conventions.
5. Round-trip derived RTPLAN and RTDOSE through the clinical DICOM environment without delivering the derived plan.

### Stage B — static beam model

Compare calculations with measured data for all commissioned energies:

- PDD/TMR over clinically relevant depths and SSD/SAD;
- in-plane and cross-plane profiles for small, medium and large fields;
- output factors, including small fields with suitable detectors/correction factors;
- off-axis response and diagonal profiles;
- MLC transmission, interleaf leakage, tongue-and-groove, rounded-leaf-end and dosimetric leaf gap behavior;
- asymmetric fields, jaw tracking and representative off-axis apertures.

### Stage C — dynamic delivery

- sweeping-gap tests across gap size and speed;
- picket fence and alternating-leaf patterns;
- dose-rate/gantry-speed/leaf-speed combinations near delivery limits;
- representative IMRT and VMAT benchmark plans;
- clockwise/counter-clockwise arcs and collimator-angle combinations.

### Stage D — end-to-end phantom validation

Use independent measurements such as ion chamber, film, EPID and/or a commissioned detector array. Include simple and complex cases, multiple target locations, low-dose regions and clinically representative heterogeneity if supported. Predetermine acceptance limits and investigate systematic spatial or dosimetric bias rather than relying only on aggregate gamma pass rate.

### Stage E — release and ongoing QA

- lock software, Geant4/OpenGATE, machine model, CT calibration and random-seed policy;
- retain validation datasets and expected results as regression tests;
- perform independent code review and risk analysis;
- define change control for machine service, MLC recalibration, TPS upgrades and model edits;
- trend reference cases and Monte Carlo uncertainty;
- prohibit clinical use when version/hash or commissioning status is unknown.

## 11. Uncertainty budget

At minimum assess:

- statistical Monte Carlo uncertainty;
- source energy/focal-spot and head-geometry uncertainty;
- absolute calibration and monitor-unit normalization;
- MLC/jaw position, leakage and transmission parameters;
- CT HU, density and material assignment;
- phantom setup/isocentre and DICOM coordinate mapping;
- dose-grid resolution and resampling/interpolation;
- reference measurement/TPS dose uncertainty;
- delivery interpolation between DICOM control points.

Sensitivity tests should vary influential inputs within realistic tolerances and quantify changes in central dose, profiles, DVH-like summary regions and gamma.

## 12. Known limitations of version 0.1

- only the OpenGATE Elekta Versa HD/Agility research plug-in is wired into the runner;
- no detector-response model for Delta4 diodes;
- a fixed planning anatomy for patient course recalculation;
- one isocentre per job;
- version 0.1 rejects non-zero couch angles because the wired OpenGATE Versa dynamic-head contribution does not model couch rotation; there is no non-coplanar collision model;
- no wedge, electron, proton, FFF-specific or accessory validation logic;
- the example CT mapping treats all phantom material as water;
- no automatic retrieval of a phantom isocentre from RT Structure Set;
- the interpolated gamma calculation can be computationally expensive at high interpolation fractions;
- clinical workflow controls, authentication, audit trails and electronic approval are outside this prototype.

## 13. Authoritative technical references

- Geant4 documentation and medical DICOM example: <https://geant4.web.cern.ch/docs/>
- OpenGATE 10 linac contribution: <https://opengate-python.readthedocs.io/en/10.0.2/user_guide/user_guide_contrib_linac.html>
- OpenGATE image volumes and CT materials: <https://opengate-python.readthedocs.io/en/master/user_guide/user_guide_reference_volumes.html>
- OpenGATE DoseActor: <https://opengate-python.readthedocs.io/en/10.0.1/user_guide/user_guide_reference_actors.html>
- DICOM PS3.3 RT Beams control points/meterset: <https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_c.8.8.14.html>
- DICOM PS3.3 RT Dose module: <https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_c.8.8.3.html>

