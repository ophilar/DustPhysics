# Research program: polarization-dependent acquisition of vehicle-raised dust

## Primary objective — user clarification, 2026-12-02

Quantify how much LESS radiation scattered (reflected in the user's terminology) by a dense rising vehicle dust cloud reaches an RGB or LWIR sensor when a polarization filter is inserted, compared with the same sensor without a filter. A target behind the cloud, target detection, equipment selection and polarization-camera architectures are secondary or out of scope. Prior target experiments are retained below as historical evidence. The primary comparison is passive single-filter vs no filter, at identical camera position, optics, exposure, gain, illumination, dust realization and pixel region. Evaluate 30 and 50 m first.

For channel c and a declared common spatial ROI, let S_lambda^scat=(I,Q,U,V) be source-separated externally illuminated, dust-scattered Stokes spectral radiance in the sensor basis. With spectral energy responsivity w_c (including optics; or QE times lambda/(hc) for photon-counting sensors), the primary quantity is

    R_c(theta) = 100 * (1 - P_c(filtered, theta)/P_c(unfiltered))

    P_c(unfiltered) = integral_lambda integral_ROI w_c(lambda) I(lambda,p) dOmega dLambda

    P_c(filtered,theta) = integral_lambda integral_ROI w_c(lambda) A(theta,lambda) S_lambda^scat(lambda,p) dOmega dLambda

A is the first Mueller row of the passive filter. For a linear diattenuator with measured intensity transmittances T_parallel and T_perpendicular it equals one half times [T_parallel+T_perpendicular, (T_parallel-T_perpendicular)cos(2theta), (T_parallel-T_perpendicular)sin(2theta), 0]. Use matched pixel solid angle/etendue weights; common constant factors cancel. For ideal equal-weight images the existing sum-based radiance ratio is the initial proxy. A zero unfiltered denominator yields undefined rejection. Never compute scattered radiance from absolute signed cloud contrast.

Report raw rejection (%) as the main answer and also the polarization-specific increment (percentage points) above unpolarized filter attenuation. For an ideal filter this baseline is 50%; for a real filter it is the spectral/ROI-weighted attenuation of an otherwise identical unpolarized incident field. Report mean radiance, unfiltered and filtered integrated values, signed increment, fixed-angle results and per-pixel maps. Ideal 100% rejection is possible for a fully linearly polarized field aligned with the blocked direction; a spatially varying AoLP cannot in general be rejected everywhere by one global orientation. Distinguish the global best angle derived from integrated Q,U from the unattainable per-pixel analyzer envelope. Do not choose favorable angles from the same data used for confirmatory claims. Do not average percentages across spectral nodes or pixels: integrate linear radiometric signals first.

**LWIR source boundary:** self-emission of dust is NOT externally reflected/scattered radiation. Report separately (a) scattering of external solar, sky, ground and other thermal radiation, (b) dust self-emission including scattering of its own photons, (c) direct transmitted background, (d) total observed scene radiance. The existing equilibrium complement gives dust emission and total ambient response, but the ambient response contains both uncollided background and scattering. It is not an external scattering-only measurement. A directional or spatially localized external source outside the camera rays yields a direct scattering-only control; a general external field needs native source tagging or an explicitly validated uncollided-response subtraction. At isotropic thermal equilibrium the total field has zero polarization and zero cloud contrast; that does not establish the rejection of the separate scattered component. Filter emission belongs in the actual LWIR sensor reading, not the scattered-light numerator. Report total sensor reduction separately to reveal emission and background effects.

## Evidence baseline

- Native vehicle wake and all twelve positive-time parcel snapshots mass/count reconciled. The frozen prescribed-source wake is an exploratory transport baseline, not a validated entrainment model. [Baseline](https://github.com/ophilar/DustPhysics/actions/runs/46858087760).
- Native Mie/Rayleigh full-Stokes multiple scattering, spatial Mueller mixture and analyzer interface verified on synthetic fixtures. Isothermal LTE complement passed independent pure-absorption and conservative-scattering checks; mixed thermal oracle remains outstanding.
- Cloud-only acquisition implemented at 470/520/660 nm and 8/10/12/14 micrometres, same physical loading, 30/50 m, with target removed. [10 native tests passed](https://github.com/ophilar/DustPhysics/actions/runs/46898239248). [Cloud replay](https://github.com/ophilar/DustPhysics/actions/runs/46898239093): all 14 wavelength/profile jobs completed successfully. First downstream integration completed the visible dense group, but three groups rejected loading factors differing by a single floating-point rounding step (e.g. 5.233480990551875 vs 5.233480990551874). [Failed integration](https://github.com/ophilar/DustPhysics/actions/runs/46903960439).
- At 50 m, transverse 45-degree solar propagation and reference tau=3 (defined at 520 nm/50 m, actual tau varies by wavelength), highest rejection among 0/45/90/135 degree ideal analyzers: 470 nm 59.5359% (135 degrees), 520 nm 51.3109% (135 degrees), 660 nm 63.6672% (45 degrees). At reference tau=10, 470 nm rejection 56.4199% (135 degrees). These are cloud-only monochromatic ideal-filter point estimates from four-seed ensemble radiance, full 8x6 image with equal pixel weights. No inference of complete RGB or LWIR performance, practical filter transmission or validated cloud density. Orientations selected from the exploratory data are not independent confirmation.
- [Channel integration](https://github.com/ophilar/DustPhysics/commit/c98469350c6a4c76cccf44269dea89cab79fed7d) implemented; first downstream artifact verification pending. RGB uses three relative measured Nikon D5100 response nodes with flat normalized illumination; LWIR uses four nodes with ideal flat energy response. These are explicit coarse proxies, not calibrated broadband sensor models.
- Current cloud_maps reports fraction_radiance_retained for observed Stokes, sufficient for visible dust-only raw rejection by 1 minus retention. It also reports signed contrast changes (secondary). The LWIR observed result is thermal-only with isotropic surroundings and cannot answer the primary scattered-radiance question. Native source arrays are retained but emitted and scattered external radiation are not yet separately analyzed across LWIR.

## Remaining work — dependency-ordered living execution plan

Status labels: implemented = source present; verified = specified evidence observed; partial = some implementation or evidence exists; open = required work remains. Complete each item only against its evidence requirement. Existing repository modules and upstream solvers own their respective capabilities; no duplicate transport solver, redundant data stores or gratuitous abstractions.

| ID | Remaining task | Status / dependency | Completion evidence |
|---|---|---|---|
| D01 | Complete seven-node cloud-only screen and dense shards; verify downstream RGB/LWIR integration, recover incomplete jobs without rerunning validated cases | Partial; current replay | Every expected artifact reconciled to source hashes, matching geometry, loading and seed conditions; explicit missing cases; integration artifacts and reports |
| D02 | Make filtered/unfiltered SCATTERED radiance rejection the canonical metric at mono and band levels, including raw values, unpolarized reference, percentage-point increment, ROI and pixel weights, fixed-angle curves and global angle envelope | Partial; cloud_acquisition/instrument and band integration exist | Analytic unpolarized, fully polarized, mixed/cancelled spatial polarization, complementary analyzer, zero-signal and spectral-integration tests; source-resolved output |
| D03 | Add LWIR external-illumination scattering-only acquisitions with directional solar and anisotropic thermal sky/ground sources; separate direct, scattered and emitted components; use native transport and validated decomposition | Open; native transport and isothermal complement exist | No-dust and pure-absorption yield zero scattered contribution; independent single-scattering Rayleigh/Mie reference; full-order source superposition and energy/equilibrium checks; 8–14 micrometre images |
| D04 | Use traceable physical spectral illumination: existing TSIS spectrum adapter, direct/diffuse ground-level solar conditions, thermal sky and ground radiance/emissivity and atmospheric transmission over 30/50 m | Partial; source adapter exists, camera integration open; D03 | Source hashes, physical units, explicit atmospheric/illumination assumptions; independent source-off controls |
| D05 | Expand visible optical material nodes to cover sensor passbands; use finer original LWIR tables; verify shortwave transcription against publisher data; explicitly justify any interpolation of optical constants within measured support | Partial; material adapters exist | Spectral convergence of each rejection ratio, provenance and uncertainty; no extrapolated or silently invented wavelengths |
| D06 | Integrate measured camera spectral responses over full RGB and LWIR passbands, including optics, responsivity convention and pixel etendue; apply wavelength-dependent analyzer BEFORE integration | Partial; coarse operator exists; D02/D04/D05 | Synthetic spectral cancellation and independent quadrature tests; full response data and matched units; per-channel R/G/B and integrated LWIR rejection |
| D07 | Model real passive RGB and LWIR polarizers using transmission/extinction ratio vs wavelength, angle and incidence; account for LWIR filter thermal emission/reflection and unfiltered optical path | Open; D02/D06 | Measured or traceable filter curves; calibrated unpolarized attenuation and ideal-limit tests; raw scattered reduction, additional polarization-specific rejection and total detected radiance reported separately |
| D08 | Sweep physical regimes: actual 30/50 m geometry, common reference optical depths baseline/0.1/1/3/10, solar elevation/azimuth, thermal illumination direction, ground/sky/dust temperatures, filter orientation and representative ROI | Partial; first profiles run; D02–D07 | Complete condition manifest and source-resolved filtered/unfiltered results for both bands, including unfavorable cases; all angle comparisons at identical physical state |
| D09 | Quantify time-dependent rising-cloud acquisition across all native 0–6 s snapshots; add independently justified higher-load/size populations, composition uncertainty, morphology/non-sphericity and possible dependent-scattering limitations | Partial; snapshots reconciled, current imaging only final physical 5.99 s; D08 | Time-aligned images and mass provenance; sensitivity to particle distributions and material/model uncertainty; physical plausibility of dense loading; additional native simulations only when needed |
| D10 | Numerical convergence for cloud rejection, not the prior target proxy: voxel spacing, parcel population, angular resolution, spectral quadrature, image/ROI resolution, scattering order and Monte Carlo sample count | Partial; native benchmarks and prior target-specific refinements exist; D02–D09 | Fixed physical loading across refinements; independent seeds and uncertainty of ratios from paired raw sums; declare numerical tolerance and show convergence or unresolved regimes |
| D11 | Instrument measurement realism: exposure/gain lock, linear raw RGB or LWIR radiometric output, read/dark noise, shot noise and uncertainty, saturation, vignetting and filter insertion calibration; realistic filter orientation and reproducible paired acquisitions | Open; D06/D07 | Predicted measurement error and bias; no autoexposure, gamma or display contrast as radiometric evidence; declared calibration/measurement assumptions |
| D12 | Produce regime map, table, and images of actual scattered-light reduction; quantify uncertainty and verify conclusions on held-out seeds and physical configurations with angle preselected | Open; D08–D11 | RGB and LWIR rejection percentages, baseline attenuation and selective increment with intervals; absolute source radiance; global vs pixel-wise orientation distinguished; documented limitations |
| D13 | Prepare real-world experimental petition and measurement protocol solely for the clarified question | Open; D12 | Prioritized dense-cloud conditions, predicted measurable rejection and uncertainty, paired filtered/unfiltered protocol, dust mass/size/loading and illumination instrumentation, thermal source separation strategy, calibration, controls, replication and independent validation plan |

### Acceptance and decisions

Primary final output is the percentage reduction in scattered radiation per RGB channel and across the LWIR band versus an unfiltered sensor, tabulated at each physical regime; absolute radiance and the excess over ordinary filter attenuation accompany it. Keep source-separated thermal emission and total-scene acquisition secondary. Use raw linear sensor measurements, equal illumination, exposure, aperture, gain and ROI, and maintain consistent photon/energy response conventions. The existing data supports only exploratory monochromatic conclusions. No minimum worthwhile rejection, required accuracy, camera/filter model, ROI, field illumination, or real dust distribution has been approved; record explicit sensitivity assumptions, propose the needed numerical/measurement tolerances before confirmatory runs, and do not invent acceptance thresholds. Report results regardless of whether suppression exceeds the unpolarized reference. No purchase or real-world experiment authorization is implied.

### Restart

Finish D01, implement D02 and D03 using the existing cloud_acquisition, instrument, imaging, thermal and vehicle_imaging modules, then D04–D07. D03 is the key scientific gap: the currently available thermal-only LWIR experiment is not a measurement of reflected/scattered dust radiation. Do not extend the historical target-detection study as the primary research question. Preserve existing native data and all contrary evidence.

## Historical secondary target study

## Decision to support

Determine whether polarization-resolved passive imaging yields a practically meaningful, robust improvement in target detectability through dynamic vehicle-generated mineral dust at 30 m and 50 m, and identify a small set of real-world experiments worth funding. Simulation is a hypothesis-screening tool, not a substitute for measurement. Negative and inconclusive regimes are part of the deliverable.

## Research hypotheses

- H1: when dust-scattered light and target-originating light have distinct Stokes states, polarization-resolved acquisition can improve discrimination relative to intensity-only acquisition under matched resources.
- H2: the benefit depends on optical thickness, angular illumination, particle size and material, wavelength, multiple scattering, target polarization and thermal emission; a universal improvement is not assumed.
- H3: in LWIR, independently specified thermal radiance and dust self-emission may reduce or change the usable polarization contrast.

## Canonical evidence and execution

Use existing physics engines, parcel readers, material data, spatial phase models, instrument response and native renderers; no new independent CFD or vector solver. See [engine ownership and numerical evidence](engine-ownership.md). The baseline native carrier and dust snapshot archive is identified by `vehicle_baseline_run_id` in [replay configuration](../benchmarks/foam_replay_config.json). Reuse it for optical experiments. Report the exact snapshot hash and time, carrier package/version, mesh, source, material table identity, camera geometry, random seed, angular refinement, solver configuration and sampling budget.

| Stage | Required evidence | Current state (2026-12-02) |
|---|---|---|
| Native carrier and prescribed dust transport | Native flow/parcel output, mass conservation | Passed |
| Optical snapshot reconciliation | Native total and active/inactive parcel mass and counts, all mapped to exact native write time | Passed: all 12 positive-time exports reconciled to their preceding physical state |
| Native vector solver | Heterogeneous Mie and Rayleigh oracle, spatial Mueller blend, multiple scattering and analyzer tests | Passed for synthetic fixtures |
| Vehicle scene acquisition | Common geometry at both standoffs, source-tagged clean/dusty Stokes images, calibrated or explicitly illustrative target/ground | Passed: first 520 nm native diagnostic-plane images at 30/50 m, two seeds |
| LWIR emission and propagation | Kirchhoff-consistent cell source, thermal emission propagated through extinction and scattering; analytic pure-absorption slab and independent vector comparator | Isothermal analytic native absorption/conservative checks passed; LWIR vehicle screening implemented, execution pending; nonuniform temperature remains separate |
| Regime map | Matched-resource comparisons, replicated seeds and uncertainty, convergence and sensitivity | Initial 520 nm loading/brightness screen passed; expanded visible spectral/directional screen pending |
| Experimental proposal | Ranked test conditions, predicted effect and uncertainty, measurement protocol | Pending |

## Experiment design

Start with the existing 30/50 m diagnostic plane and existing visible/LWIR material samples. Treat prescribed-source frozen RANS and spherical independent scattering as screening assumptions. A diagnostic plane is not a geometrically validated vehicle image. Next use native vehicle and ground geometry with traceable radiometric boundary conditions. Use identical parcel population, geometry and exposure for each matched acquisition comparison. Explicitly record sensor basis, FOV, target extent, spectral response, illumination vector and spectral irradiance; use physical units and distinguish radiance per wavelength from integrated photon count. Compare target present and absent with identical background and source configuration. Isolate target-originated, solar-scattered and thermally emitted radiance by linear source superposition where the transport model supports it.

Sweep these independent dimensions after the baseline is reconciled:
- wavelength: existing measured material nodes in visible (470, 520, 660 nm) and LWIR (8, 10, 12, 14 micrometres); no invented cross-band interpolation;
- standoff: 30 and 50 m; time: native 0–6 s snapshots;
- illumination: solar elevation/azimuth and, if later justified, controlled illumination, with the chosen geometry reported;
- optical depth: compute from actual sightlines, then vary source loading explicitly with fixed-carrier approximation disclosed; separate from the independent slab benchmarks at optical depths 0.01–10;
- particle populations: measured or explicitly prescribed size distributions, material-index uncertainty, loading, morphology and temperatures;
- instrument: intensity-only, one passive analyzer at fixed orientation, complementary dual-channel analyzer; evaluate orientation learned on separate conditions from those used to report performance.

## Observables and success criteria

Retain Stokes images and source-separated radiance. Report direct transmission, dust radiance, degree and angle of linear polarization, target and background contrast, absolute target photon throughput and rejected dust fraction. Reuse the native analyzer and existing pooled-Poisson separation proxy. For expected counts under the same incident photons/exposure, report intensity and complementary-channel squared mean separation, their difference and their square-root ratio where defined. Do not interpret the proxy as detection probability. A single absorbing analyzer can lose useful photons; compare with the same exposure and aperture and report optical throughput. Include detector/read/dark noise, bandpass and analyzer emission when supported by equipment data. Estimate detection performance with held-out target/background trials once a noise and target model is defined.

Numerical acceptance: retain existing solver and mass-audit tolerances; require empirical convergence in grid spacing, parcel density, angular tabulation, sampling and scattering-order truncation where applicable. Record repeat-seed uncertainty and distinguish numerical, physical-model and material uncertainties. Use a held-out set of physical configurations to avoid selecting and evaluating a favorable orientation on the same observations.

Scientific screening: report benefit when a prespecified uncertainty interval for the matched-resource improvement lies above zero and remains above a user-approved engineering relevance threshold under plausible perturbations. Report inconclusive and adverse regimes as such. No numerical practical threshold, detector or experimental budget has yet been approved. Confidence interval method, replicate count and relevance threshold must be registered before the final sweep, not chosen after seeing results.

## Experimental petition deliverables

A regime map with absolute effect sizes and uncertainty, representative clean/dusty/analyzed images, sensitivity and convergence evidence, reproducible source and configuration hashes, a shortlist of promising and control conditions, and a proposed test protocol. Measure dust size distribution and concentration, vehicle speed and wake, illumination geometry and spectrum, target/ground/dust temperature, synchronized calibrated Stokes channels and conventional imagery. Compare measured and predicted observables using declared calibration and test splits. A successful simulation screening justifies an experiment to test the hypothesis; it does not establish real-world performance.

## Restart

All twelve positive-time exports reconciled and initial vector images rendered. Continue with explicitly configured frozen-population optical-depth and target-brightness sensitivity, spectral/illumination sweep, thermal emission, and converged held-out matched-resource experiments. The initial thin-cloud result provides a control, not a general polarization-benefit result. Preserve all negative or unresolved evidence.


## Initial dense-wake evidence (520 nm)

[Native run](https://github.com/ophilar/DustPhysics/actions/runs/46858796718) completed all 60 paired conditions and 240 analyzer comparisons. At 50 m, faintest normalized target (0.01 multiplier), 45/135° channel pair, the two-seed mean dual gain was 1.02325, 1.02033, 1.00632, and 1.00628 for reference tau 0.1, 1, 3, and 10 respectively. Retained target radiance was 89.27%, 32.22%, 5.86%, and 0.04793%. All single absorbing analyzer gains remained below 1. These are screening results with arbitrary source brightness, not calibrated performance or confidence intervals. At tau 10 absolute target signal is extremely small; relative gains alone are not evidence of useful detection. The next screen uses the same audited population and common loading factors, all three visible material nodes (470/520/660 nm), three explicit 45-degree illumination directions, four seeds, all existing loading, brightness and analyzer conditions. The direction names describe the propagation vector relative to the wake x axis. Retain source-tagged radiance, intensity-weighted DoLP, absolute separation increment, detectability relative to clean target-only acquisition, ensemble-mean radiance metrics and replicate ranges. Ranges are numerical sensitivity diagnostics, not confidence intervals. Final convergence, held-out confirmation and LWIR thermal transport remain necessary.


## LWIR thermal screening

The native isothermal thermal complement passed its [heterogeneous absorption and conservative-scattering validation](https://github.com/ophilar/DustPhysics/actions/runs/46868176573). At 8/10/12/14 µm use the same audited wake and visible-reference loading factors, a closed black diagnostic target, uniform isotropic thermal surroundings at 293.15 K and explicit dust/target temperatures in the shared configuration. Source-only emission, warm-target contrast and equilibrium background are obtained by linear combinations of unit-boundary and unit-target full-Stokes renders. All temperature cases reuse these renders. Thermal-only screening excludes direct solar illumination, ground/vehicle emissivity differences, nonuniform dust temperature and calibrated detector noise. Signed small residuals from the equilibrium subtraction are retained and counted; they are not silently clipped or presented as resolved dust-only polarization. Compare each analyzer using the same background and target contrast and the clean scene with the same ambient radiance. The visible and LWIR runs use the same acquisition pipeline and separate wavelength shards for parallel verification.


## Visible candidate and held-out confirmation

[Exploratory seven-wavelength run](https://github.com/ophilar/DustPhysics/actions/runs/46868705626) completed 470 nm and thermal 8/12/14 µm. The 520, 660 and 10 µm jobs were cancelled at the 50-minute job limit; their logged completed conditions remain partial evidence, not completed shards. At 660 nm, 50 m, common loading normalized to 520 nm tau=0.1 (actual central tau 0.10906), transverse 45-degree illumination and faintest target, the four-seed ensemble dual gain is 1.21715 (replicate range 1.21210–1.21995), fixed 45-degree analyzer gain 1.07722 and dual separation relative to clean target-only acquisition 0.43456. Target radiance retention 0.88104, background intensity-weighted DoLP 0.46312. At 470 nm the strongest completed exploratory dual gain was 1.11511; at 520 nm the partial maximum was 1.03196. Thermal-only completed shards and partial 10 µm results have gains within approximately 1.2e-6 of unity, under idealized blackbody assumptions. The 660 nm condition is selected from exploratory data, not a confirmed experimental claim.

Confirm the preselected 45/135-degree pair on held-out seeds 101–104 at both distances, the same loading multiplier and transverse solar elevations 30/45/60 degrees. Compare 0.5 m and 0.25 m voxelization, 8x6 and 16x12 films, and angular phase tolerance 0.002 vs 0.0005 independently, at 16,384 samples/pixel. Keep the physical population and reference loading from the original grid fixed across refinements; report new central optical depths rather than renormalizing the refined grid. These are numerical sensitivity tests, not a completed physical convergence study. Per-seed ranges are not statistical confidence intervals; a user-approved engineering relevance threshold, calibrated detector and independent physical conditions remain necessary. Relative metrics at each resolution compare matched sensors; absolute pixel-summed normalized separation is not directly comparable across pixel counts without throughput scaling. Preserve baseline and dense cases as separate CI shards and persist each completed condition incrementally. No coverage removed.


### Channel-level evidence

Cloud-only replay produces native spectral Stokes arrays with matching physical loading and camera geometry. The downstream Cloud spectral channel integration workflow reads completed same-run wavelength artifacts, validates identical physical conditions and seed lists, integrates response-weighted observed, clean and dust-source Stokes separately, and computes analyzer and polarization maps after spectral integration. It preserves seed-resolved channel images. The first RGB response proxy uses exact Nikon D5100 (NPL) relative response nodes from the Colour dataset (Darrodi et al. DOI 10.1364/JOSAA.32.000381; dataset blob 8ac62c343e1d0f005485ee536e01e451a4b6c689, BSD-3-Clause). No extrapolation or assumed full spectral coverage. The source-only signed numerical residual is retained, not clipped; observed thermal contrast can be zero despite nonzero emission. Prior target profiles remain available through the existing command-line profile selector; default CI now runs only cloud profiles. Native replay and downstream integration remain to be verified.


### D01/D02 checkpoint

The integration mismatch is bounded to independent machine arithmetic, not physical loading variation. Allow only eight float64 relative machine epsilons for loading-factor equality and retain every original factor in the integrated output; exact provenance and geometry checks remain. Reprocess the successful archived cloud replay rather than rerender it. The cloud metric now explicitly reports unfiltered/filtered radiance sums, raw rejection percentage, increment above the ideal unpolarized 50% baseline, global fixed-orientation envelope from integrated Q/U and separate pixel-wise envelope. Band output explicitly identifies external scattering or total thermal observation. The ideal global and pixel-wise metrics have analytic cancellation tests. The present equal-pixel-weight, ideal wavelength-independent filter is an exploratory screen, not the final real-camera radiometric model. Native tests and corrected integration pending.


### D03 checkpoint: directional LWIR scattering

Add cloud_scatter_screen and cloud_scatter_dense profiles at 8/10/12/14 micrometres, same source directions, reference loading factors and geometry as visible, with no emitting surfaces, environment or thermal volume source. The only incident source is a collimated off-axis directional emitter. The resulting image is external scattering alone, with all native scattering orders; no target or direct background. Unit spectral irradiance is a normalized response screen, not actual solar or thermal sky irradiance. Profile labels, source provenance and normalized units are explicit. Existing thermal-only and visible profiles remain available through the CLI; default replay matrix now advances the new eight LWIR scattering jobs, avoiding repeat of completed baseline studies. The band integrator accepts the new profiles and distinguishes external scattering from thermal observed radiation. Added a native LWIR scattering control for no dust, pure absorption and a 90-degree Rayleigh single-scattering analytic reference. Native execution pending. General anisotropic thermal sky/ground source tagging and physical spectral weights (D03/D04), realistic filter and sensor response remain open.


### D01/D03/D04 checkpoint

[Corrected band integration](https://github.com/ophilar/DustPhysics/actions/runs/46905813863) passed all four existing groups; D01 baseline completed. At 50 m and transverse 45-degree illumination, reference tau 3, separate per-channel four-angle maxima are R 58.9931% (45 deg), G 51.6162% (135 deg), B 54.7997% (135 deg); at tau 10, R 57.3948% (45 deg), G 50.8542% (45 deg), B 51.9534% (135 deg). A physical single filter must use one common orientation; per-channel maxima are not simultaneous. These remain three-node flat-spectrum RGB ideal-filter proxies. [Directional LWIR replay](https://github.com/ophilar/DustPhysics/actions/runs/46906066934) has partial completed evidence at reference tau 3, 50 m, transverse illumination: 8 um 97.0841%, 12 um 94.8846%, 14 um 97.7268%, all at 135 degrees. At tau 10: 8 um 95.6683%, 12 um 90.6154%. These measure only externally scattered directional radiation and not total thermal sensor signal. Remaining LWIR jobs and integrated band output pending. The new 90-degree single-scatter test passed intensity and zero-dust/absorption controls but strict analyzer cone validation rejected native near-boundary float32 Stokes. Correct the test to independently verify raw native polarization against the analytic fully polarized reference, then test the exact analytic Stokes in the instrument. Production cone validation unchanged; rerun pending.

D04 first step: reweight archived unit-irradiance external scattering Stokes at the existing nodes using the repository's verified TSIS-1 full-spectrum reference acquisition (doi:10.25980/249q-fs39). Retain the original flat-screen output and a separate solar-weighted output, full source hash/header and sampled native values. Relative weights are normalized by maximum sampled irradiance within each band, so output is a relative spectral response, not absolute ground-level radiance. Apply source weights before Stokes integration and nonlinear ratios. Thermal-only spectra remain unchanged. Native solar-weighted integration pending. Ground-level atmospheric transmittance, diffuse illumination and anisotropic thermal illumination remain open.


### D03 independent LWIR single-scattering diagnosis (2026-12-02)

All eight directional LWIR replay shards completed successfully in [run 46906066934](https://github.com/ophilar/DustPhysics/actions/runs/46906066934). Independent exploratory calculation using SciPy spherical Bessel functions, not miepython or Eradiate, confirms the wavelength dependence. The exact Niger nominal complex indices and unscaled central optical depths were extracted from [native artifact 15619094368](https://github.com/ophilar/DustPhysics/actions/runs/46906066934/artifacts/15619094368), vehicle-sightlines.json. Use homogeneous spheres of diameter 1 and 5 µm, incident unpolarized light, 90° scattering, and a 1.5:1 number ratio estimated from the prescribed source mass flux divided by particle mass (not an assertion of local airborne composition).

For reproducibility, let x=pi*d/lambda, m=n+ik, psi_l(z)=z*j_l(z), xi_l(z)=z*(j_l(z)+i*y_l(z)). Compute a_l=(m*psi_l(mx)*psi_l'(x)-psi_l(x)*psi_l'(mx))/(m*psi_l(mx)*xi_l'(x)-xi_l(x)*psi_l'(mx)), b_l=(psi_l(mx)*psi_l'(x)-m*psi_l(x)*psi_l'(mx))/(psi_l(mx)*xi_l'(x)-m*xi_l(x)*psi_l'(mx)). Sum the standard Mie S1/S2 angular series through order 24, with pi_0=0, pi_1=1, tau_l=l*cos(theta)*pi_l-(l+1)*pi_(l-1). Form A=sum(N_d*|S1_d|²), B=sum(N_d*|S2_d|²); the best ideal analyzer rejection is 100*max(A,B)/(A+B). Orders 12 and 24 agreed at displayed precision.

| Wavelength µm | n | k | Actual central tau at 50 m (520 nm reference tau=3) | Independent 90° rejection % | Native transverse 135° rejection % |
|---|---:|---:|---:|---:|---:|
| 8 | 1.156 | 0.026 | 0.336 | 98.169 | 97.084 |
| 10 | 1.930 | 0.472 | 3.517 | 62.288 | 61.186 |
| 12 | 1.510 | 0.031 | 0.771 | 97.692 | 94.885 |
| 14 | 1.464 | 0.040 | 0.478 | 99.390 | 97.727 |

The 5 µm component contributes >99.9% of modeled 90° scattering at these nodes for the prescribed number ratio. At 8 µm, the 90° single-sphere ideal rejection changes from 99.94% (3 µm diameter) to 98.17% (5 µm) to 52.66% (7 µm); at 10 µm the corresponding values are 98.04%, 62.27%, 87.92%. At 60° scattering, the two-size mixture's best rejection falls to 75.88%, 63.45%, 73.72%, 76.58% at the four wavelength nodes. Thus the strong transverse LWIR result is consistent with independent-sphere Mie physics but highly population- and geometry-sensitive. The 10 µm dip is already present in the single-scattering calculation; strong measured-index dispersion and actual optical depth differences warrant separate sensitivity controls. The native 135° analyzer yields approximately 50% rejection for downstream and upstream illumination. No calibrated sensor-level claim.

Next: reuse existing measured-index and particle-mixture kernels for a continuous size-distribution, material and angular sensitivity sweep; report fixed-filter orientation, actual extinction and scattering optical depths at each wavelength, and integrate the full measured spectral grid before nonlinear rejection. Validate sensitivity to nonsphericity using the existing DDA engines. Keep external thermal sky/ground scattering and dust self-emission separate, then evaluate absolute sensor radiance. This is an independently calculated screening checkpoint, not a committed executable test or validation of real dust.


### D09 LWIR size-distribution and material sensitivity (2026-12-02)

Executed an independent SciPy 1.17.0 spherical-Bessel Mie-series screening calculation using the preceding reference formula and exact [original publisher archive](https://github.com/ophilar/DustPhysics/actions/runs/46628411201/artifacts/15479190582), source.zip SHA-256 60990347ba840786ed503037c9641314d9a804fc2af2ca89d124b83b8f31e5bc. The two-size 90-degree reference reproduced 98.168607, 62.287527, 97.691776, 99.389703% at 8/10/12/14 µm. The new experiment assumes independent spherical particles, unpolarized directional incident light, flat incident spectral energy irradiance and detector energy response, and a fixed analyzer blocking S1 relative to the scattering plane. These are deliberately illustrative controls, not measured distributions or ground-level illumination.

Integrate differential scattering intensities |S1|²(lambda/2pi)² and |S2|²(lambda/2pi)² against a number-weighted lognormal density in log diameter, truncated and normalized on 0.1–50 µm, then integrate spectral intensities before taking their ratio. Median diameters 1, 3, 5, 10 µm; geometric standard deviations (GSD) 1.5 and 2.0. Uniform log-diameter trapezoidal quadrature, 401 and 801 nodes; Mie series order ceil(x_max + 4*x_max^(1/3) + 12) per wavelength, x=pi*d/lambda; angular recurrence as in the preceding checkpoint. For the four-node Niger sweep, maximum change across all 8 distributions, 7 angles (45,60,75,90,105,120,135 degrees), monochromatic and band ratios was 0.01698 percentage points. For full Niger spectral integration, compare 151 wavelength / 201 diameter nodes against 301 wavelength / 401 diameter nodes; maximum change at 90 degrees was 0.04189 percentage points. This verifies numerical sensitivity of this limited quadrature only.

| Number median µm | GSD | Niger four-node, 90° (%) | Niger full 8–14 µm, 90° (%) | Niger four-node, 60° (%) | All 19 samples four-node, 90° range (%) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.5 | 97.742 | 98.757 | 75.71 | 97.742–99.330 |
| 3 | 1.5 | 77.575 | 81.204 | 65.97 | 77.575–85.247 |
| 5 | 1.5 | 62.676 | 64.088 | 59.60 | 60.932–68.657 |
| 10 | 1.5 | 51.930 | 50.912 | 50.64 | 45.604–54.348 |
| 1 | 2.0 | 79.449 | 81.510 | 65.74 | 79.134–84.672 |
| 3 | 2.0 | 62.082 | 62.735 | 57.57 | 57.394–66.540 |
| 5 | 2.0 | 55.732 | 56.061 | 53.97 | 49.790–59.427 |
| 10 | 2.0 | 51.936 | 52.934 | 51.80 | 44.990–56.040 |

Values below 50% are valid fixed-orientation rejection: the other polarization is preferentially attenuated by a rotated analyzer. No per-wavelength or per-angle optimization. At fixed 90-degree scattering the size effect is substantially larger than composition variability in these screened distributions. The fine-narrow result survives full Niger spectral quadrature; broader or coarser populations approach ordinary 50% attenuation. The original two-point population's four-node single-scattering broadband rejection is 75.239%, not 97%. The full-band result uses all 301 original Niger nodes at 0.02 µm spacing. All 19 samples were assessed at the four common nodes only. Local calculations executed and documented; no new production solver, CI run, or measured size distribution claimed.

Next: obtain measured size distributions or clearly justified airborne vehicle-dust priors; apply them in existing native cloud transport, using the full measured spectral grid (including absorption bands), convergence controls, and wavelength-dependent filter response. Include anisotropic external thermal sky/ground radiance and separate dust emission; repeat across optical thickness and physically realistic geometries. Assess nonspherical mineral shapes using existing DDA references. No general claim of dust invisibility.


### D09 Field-informed road-dust size prior (2026-12-02)

[Chen et al., Characteristics of traffic-induced fugitive dust from unpaved roads, 2017](https://doi.org/10.1080/02786826.2017.1347251) reports airborne number mode near 2 µm, mass mode near 7 µm in its abstract and 10 µm in its conclusion, and particles up to approximately 50 µm. The combined APS/LPI measurement uses aerodynamic and optical size measurements; the published mass calculation assumes density 2 g/cm³. Retain both mass modes as separate priors. Full measured bin counts and a source-specific size/shape conversion have not been retrieved. The following is a field-informed synthetic prior, not measured geometrical particle-size data.

For a number-lognormal density per log diameter with median D_N and log standard deviation s, constant-density spherical mass weighting shifts its mode to D_M=D_N exp(3s²). Thus D_N=2 µm and D_M=7 or 10 µm imply GSD exp(sqrt(log(D_M/D_N)/3)) = approximately 1.91 or 2.08. Use the existing illustrative Niger indices and integrate on 0.1–50 µm. Evaluate direct substitution of reported diameters, and the continuum spherical approximation D_geometric=D_aerodynamic/sqrt(rho_p/rho_0), with density 2 or 2.65 g/cm³ and rho_0=1 g/cm³. This omits dynamic shape and slip corrections; no claim of an accurate optical/aerodynamic conversion.

Independent SciPy spherical-Bessel Mie calculation executed using the archived original Niger table (verified SHA-256 60990347ba840786ed503037c9641314d9a804fc2af2ca89d124b83b8f31e5bc). Integrate S1 and S2 differential intensities over the size distribution and 8–14 µm band before computing the fraction rejected by a fixed ideal analyzer blocking S1. Flat incident spectral energy irradiance and detector response; single scattering only. 151 wavelength/401 log-diameter nodes versus 301/801, same seven angles and Mie series as preceding checkpoint; maximum change for all six road-prior cases and seven angles was <0.05 percentage points.

| Diameter interpretation | Reported mass mode µm | Rejection at 45° (%) | 60° | 90° | 120° | 135° |
|---|---:|---:|---:|---:|---:|---:|
| Direct size proxy | 7 | 57.63 | 63.14 | 72.67 | 66.78 | 58.91 |
| Direct size proxy | 10 | 56.21 | 60.49 | 67.43 | 61.79 | 54.56 |
| Spherical aerodynamic conversion, rho=2 g/cm³ | 7 | 59.10 | 66.11 | 79.23 | 72.53 | 63.25 |
| Spherical aerodynamic conversion, rho=2 g/cm³ | 10 | 57.52 | 63.12 | 73.12 | 67.20 | 59.09 |
| Spherical aerodynamic conversion, rho=2.65 g/cm³ | 7 | 59.66 | 67.25 | 81.70 | 74.42 | 64.52 |
| Spherical aerodynamic conversion, rho=2.65 g/cm³ | 10 | 58.04 | 64.16 | 75.40 | 69.26 | 60.70 |

These results support a material reduction from the initial 97% monochromatic narrow-population result, with 67–82% full-band rejection at favorable 90° scattering for the screened priors. Relative to 50% ordinary ideal-filter loss, the polarization-specific increment is 17–32 percentage points. This is not a dense-cloud or sensor-level prediction. The previous full-band size sensitivity values for GSD 1.5 were also reproduced to displayed rounding with the refined 301/801 quadrature. No new production implementation or CI tests.

Restart: acquire actual size-bin spectra and optical/aerodynamic conversion metadata; reuse existing native Mie mixture and transport pipeline for size-population sensitivity, then account for anisotropic sky/ground illumination, emission and multiple scattering. Avoid treating the synthetic priors as experimentally validated vehicle-wake source terms.


### D03/D08 all-direction diffuse illumination control (2026-12-02)

Replace the selected single-angle screening condition with an angularly integrated diffuse external source. For each upper/lower hemisphere use 4 Gauss-Legendre nodes in zenith cosine and 8 uniform azimuths; every native directional emitter receives radiance multiplied by its solid-angle quadrature weight. All emitters are present in one native full-Stokes multiple-scattering scene. Directional sources isolate external scattered radiance without a direct background. Compare isotropic illumination to illustrative upper/lower anisotropy: normalized RGB sky/ground radiance 1/0.2, LWIR blackbody brightness temperatures 250/300 K (isotropic control 293.15 K). The LWIR input already has physical spectral Planck weighting; do not apply solar spectral weights to it. These brightness temperatures and radiance ratios are sensitivity choices, not weather-calibrated measurements. Use 30/50 m and common reference tau=0.1,3,10 across all seven existing spectral nodes; retain original archived directional experiments and profiles. Test hemisphere quadrature zeroth/first/second moments, zero scattering without dust and with pure absorption, and optically thin isotropic Rayleigh scattering against the unpolarized analytic limit. Source changes are implemented; native execution and angular quadrature convergence pending. Original two-size wake retained for the first all-direction control. Field-informed size priors, full-band response, direct-plus-diffuse physical illumination, and simultaneous dust emission remain subsequent work; no sensor-level conclusion yet.


### D03/D08 broadband directional superposition checkpoint (2026-12-02)

[Native LWIR band integration](https://github.com/ophilar/DustPhysics/actions/runs/46910406830) and [RGB band integration](https://github.com/ophilar/DustPhysics/actions/runs/46911548101) passed. At 50 m and 520 nm reference tau=3, TSIS-1 weighted transverse-only rejection with a common 135-degree ideal analyzer is R 41.6588%, G 51.7222%, B 55.0214%, LWIR 80.2428%. The 45-degree analyzer reverses these values. These are coarse three-/four-node relative solar-spectrum results, not a calibrated full thermal scene.

By linearity of the native radiative transfer model, superpose the three archived unit-irradiance directional-source solutions (transverse, upstream, downstream) at equal incident weights. Calculate R_mix = sum(I_j R_j)/sum(I_j) for each fixed analyzer, using the unfiltered band radiance sums and rejection percentages in the native integration job logs; this is equivalent to adding the filtered and unfiltered linear signals before forming their ratio. No averaging of rejection percentages alone, no additional native run, no interpretation as isotropic illumination. Source normalization and matched physical state are identical within each channel.

| Reference tau | Channel | 0° | 45° | 90° | 135° |
|---:|---|---:|---:|---:|---:|
| 3 | R | 51.8191 | 51.4124 | 48.1809 | 48.5876 |
| 3 | G | 53.7343 | 49.6916 | 46.2657 | 50.3084 |
| 3 | B | 54.6852 | 49.1657 | 45.3148 | 50.8343 |
| 3 | LWIR | 40.7588 | 44.0223 | 59.2412 | 55.9777 |
| 10 | R | 51.7246 | 51.3808 | 48.2754 | 48.6192 |
| 10 | G | 52.4776 | 50.1701 | 47.5224 | 49.8299 |
| 10 | B | 53.1588 | 49.6443 | 46.8412 | 50.3557 |
| 10 | LWIR | 40.4724 | 43.1534 | 59.5276 | 56.8466 |

The multi-direction screen reduces the selective LWIR rejection from about 30 percentage points above ordinary ideal-filter attenuation to about 9 percentage points at the best of the four tested common angles. The tested RGB channels favor a different orientation. This is a sparse three-direction control, not realistic hemispheric thermal illumination. At checkpoint, the all-direction diffuse code commit 7d2187d9 had no associated Actions runs visible; native diffuse verification and field-informed particle-size integration remain open. Restart by running the existing native polarized-volume admission and OpenFOAM artifact optical replay workflows on current main, using archived vehicle run 46843580396. No rerun of CFD is required.


### RGB parity objective (2026-12-02)

The user prefers a solution in which RGB performs at least as well as LWIR. Compare matched physical dust populations and illumination conditions using the polarization-specific suppression increment above unpolarized attenuation, and allow each sensor its own fixed analyzer orientation. Do not manufacture parity through neutral attenuation, arbitrary exposure changes, cherry-picked angles or deliberate degradation of LWIR. Retain raw radiation rejection and absolute scattered radiance as separate metrics. For full RGB, report each channel separately and a declared combined response; narrowband filtering or polarization-selective channels are candidate alternatives and must report throughput and color loss.

Reanalyzed 30 matched directional conditions from [RGB band integration](https://github.com/ophilar/DustPhysics/actions/runs/46911548101) and [LWIR band integration](https://github.com/ophilar/DustPhysics/actions/runs/46910406830), using TSIS-weighted archived linear radiance sums. The exploratory RGB aggregate is the sum of the three relative response channel signals, not calibrated photopic luminance. Compute R0 and R45 from summed filtered/unfiltered radiances, then the maximum common-analyzer rejection 50+hypot(R0-50,R45-50) percent. This permits distinct globally optimal orientations for RGB and LWIR but no per-pixel or per-channel orientation optimization. Six of 30 conditions attain RGB parity with individually optimized LWIR; all six are baseline or reference tau=0.1 conditions. At 50 m, baseline downstream illumination, aggregate RGB 61.5608% versus LWIR 60.2588%; at 30 m baseline upstream, 54.6692% versus 52.5602%. For dense reference tau=3 or 10, none of the 12 matched conditions achieves parity. At 30 m, tau=3 downstream, RGB 56.3589% versus LWIR 61.2098%; at 50 m, tau=3 transverse, RGB 50.7941% versus LWIR 80.2431%. Individually optimizing the three RGB channels would yield 58.3417/51.7225/55.0215% in that transverse case, demonstrating spectral polarization cancellation but not parity. These are exploratory three-/four-node relative solar spectra and the original two-size population; they are not representative ground-level illumination or thermal camera performance.

Priority experiments: (1) complete all-direction native controls; (2) compare physically weighted visible solar/diffuse fields against LWIR solar plus anisotropic thermal fields, with external scattering separated from emission; (3) replace three visible nodes with full measured visible response and measured dust spectral indices, resolve signed Q/U cancellation across wavelengths, and assess a fixed visible polarizer versus physically realizable wavelength-selective analyzer or narrowband selection at declared throughput; (4) introduce field-informed particle-size distributions without changing physical loading between bands; (5) assess RGB parity across density and independent configurations, not just the best favorable case. Active illumination and computational polarization imaging are optional separate research directions, not part of the current passive single-filter contract without user approval. The full hemispheric code still has no visible Actions run. No new simulation result is claimed by this reanalysis.


### RGB spectral cancellation and passive-filter bound (2026-12-02)

Reanalyzed the 90 monochromatic visible cloud conditions in [native optical replay 46905814086](https://github.com/ophilar/DustPhysics/actions/runs/46905814086), matched to 30 broadband solar-weighted LWIR conditions in [band integration 46910406830](https://github.com/ophilar/DustPhysics/actions/runs/46910406830). At 50 m, transverse directional illumination, reference tau=3, the 470/520/660 nm ideal global analyzer rejection envelopes are 59.5359/51.3113/63.6677%, respectively, at rejecting angles 134.929/134.319/45.256 degrees. The opposite linear Stokes orientations explain cancellation in the aggregate RGB response (50.7941%). Selecting the best of these three wavelength nodes increases exploratory RGB parity from 6/30 to 13/30 matched conditions, but 0/12 dense conditions (reference tau=3 or 10) achieve LWIR parity even with wavelength and orientation selected after seeing the results. The nodewise optimum is an optimistic envelope, not a validated filter design or full-color acquisition.

For a positive spectral response w(lambda), define the integrated I and complex linear polarization P=Q+iU. A common ideal analyzer yields maximum rejection R=50*(1+|integral(wP)|/integral(wI)). The triangle inequality implies R <= 50*(1+integral(w|P|)/integral(wI)) <= sup_lambda R_lambda, even with ideal wavelength-dependent rejecting axes. Spectral selection or retardance can recover cancellation but cannot increase the original wavelength-resolved linear polarization; wavelength-dependent axes are an optimistic mathematical bound, not an off-the-shelf linear filter. Neutral loss must not be counted as selective polarization gain. A fully polarized input can only be assumed where supported by the physical source model.

For equal-incident-weight superposition of the three archived illumination directions, sum the monochromatic Stokes signals before calculating analyzer rejection. At 50 m, reference tau=3, maximum 470/520/660 nm rejection is 56.2654/53.5958/52.5406%, respectively; at tau=10, 54.3111/52.3698/52.4595%. The 470 nm ideal analyzer at fixed 0 degrees gives 56.0585/54.1600% at tau=3/10, versus best LWIR broadband 59.2412/59.5276% for the same sparse three-direction screen. At 30 m the 470 nm envelope is 57.2662/55.6585%. Blue-selective filtering is a useful candidate for multi-direction illumination, red for the favorable transverse-only source; no robust universal selection is established. Narrowband color and throughput costs require actual bandpass and detector response, and cannot be determined from isolated nodes alone.

Next: obtain denser visible spectral material and sensor-response sampling, prioritizing the original published Niger visible nodes, compare with physically weighted full hemispheric illumination and realistic particle distributions, and evaluate held-out conditions with fixed spectral selection and filter angle. The latest native diffuse commit still has no visible Actions run. This checkpoint is reanalysis of existing native results, not a new transport execution.


### Dense-only continuous illumination correction (2026-12-02)

Research scope is dense clouds only, passive polarization filtering of external dust-scattered radiation, RGB versus LWIR, all-direction illumination, shared physical population/loading. Exclude thin-cloud cases from candidate ranking and default replay. Dense reference optical depths 3 and 10 at 520 nm/50 m retained; actual spectral optical depths remain explicit. No favorable single-direction optimization as evidence for parity.

Independent local SciPy spherical-Bessel Mie calculation using exact archived material indices from vehicle-sightlines.json ([artifact 15619094368](https://github.com/ophilar/DustPhysics/actions/runs/46906066934/artifacts/15619094368)) assessed the proposed 4x8 zenith/azimuth quadrature per hemisphere for the original 1 and 5 µm diameters at all seven nodes. For normalized spherical phase functions, the isotropic-source angular intensity integral is exactly 1. With 5 µm particles at 520 nm along the horizontal camera axis the discrete 64-source sum is 4.233071; at 470 nm 3.380713 and at 660 nm 4.197449. Worst relative intensity error across wavelengths, two sizes, and camera azimuth offsets 0/2.5 degrees falls from 323.31% (4x8) to 172.54% (8x16), 62.83% (16x32), 4.27% (32x64), and <2e-12% (64x128). The largest spurious linear polarization fraction at 4x8 is 0.040408. This is a source-integration diagnostic, not a thin-cloud result or a new dense-cloud transport prediction. The calculation uses standard Mie amplitudes through ceil(x+4*x^(1/3)+12), normalized P11=(|S1|²+|S2|²)/(4*pi*sum((2l+1)(|a_l|²+|b_l|²))); rotate local P12 into the outgoing camera basis before integration. The prior low-order Rayleigh moment checks do not establish Mie angular convergence.

Rather than increasing the emitter count to 16,384, reuse the native continuous environment emitter and eovolpath hide_emitters option (documented at https://eradiate.readthedocs.io/projects/mitsuba/stable/generated/plugins_integrators.html). Equal sky/ground radiance uses an exact constant emitter; asymmetric hemispheres use native lat-long bitmap, latitude resolution 256 with interpolation only near the horizon. Preserve external-scattering-only acquisition, no directly visible environment contribution and no dust self-emission. Require native tests that hide_emitters produces zero for empty/pure-absorbing media and yields I=1-exp(-tau), Q=U=V=0 under isotropic conservative unit boundary illumination for tau=3 and 10; verify environment-map pole orientation and radiance with clear-medium controls. These are solver checks, not additional research scenarios. Native environment-map resolution and sampling convergence remain pending. Removed the unexecuted diffuse screen profile from the default matrix; only seven dense band shards with both reference loadings. Previous historical directional profiles/artifacts preserved. Native runtime unavailable locally (Eradiate/Mitsuba absent), Actions runs for the earlier diffuse commit not visible, and connector has no workflow-dispatch action. No native verification or new RGB parity result claimed. Restart with native admission and dense optical replay on current main.


### Dense-cloud computational acceleration (2026-12-02)

Canonical scope remains external scattered radiance only, passive filter, dense reference optical depths 3 and 10, continuous all-direction illumination, matched RGB/LWIR physical states. No change to science objective or scattering order.

Source reconciliation:
- [Eradiate kernel v0.5 changelog](https://eradiate.readthedocs.io/projects/mitsuba/stable/changelog.html): eovolpath supplies DDIS and residual ratio tracking; native extremum structures provide spatial bounds. Keep existing solver and avoid duplicate transport implementation.
- [Extremum grid documentation](https://eradiate.readthedocs.io/projects/mitsuba/stable/generated/plugins_extremum.html): native grid DDA uses volume extrema, matching volume transform and scale. [Upstream atmosphere construction](https://github.com/eradiate/eradiate/blob/main/src/eradiate/scenes/atmosphere/_core.py) wires the same extinction volume, extremum, resolution and use_rrt into the medium. Use this pattern, with the same existing volume object; no downsampling of physical extinction or phase.
- [Integrator documentation](https://eradiate.readthedocs.io/projects/mitsuba/latest/generated/plugins_integrators.html): VROOM assumes a single directional emitter and independent sampler. Do not switch to it for continuous diffuse illumination. DDIS is distinct; retain current native default until its continuous-emitter behavior is verified.
- Existing Mueller tables already use native irregular-node-capable tabphase_polarized; current generator refines uniform cosine grids and tests normalization, asymmetry and matrix L1 error. Adaptive nonuniform subdivision is a candidate, to be compared against an independently refined grid. Do not truncate forward peaks or replace full Mueller transport with scalar approximations.
- [IPRT phase B](https://doi.org/10.1016/j.jqsrt.2018.01.024) and [benchmark index](https://www.libradtran.org/iprt/doku.php?id=benchmarks:benchmarks): independent 3-D vector transfer comparisons are a subsequent validation target. Plane-parallel vector discrete ordinates are useful reference problems, not a replacement for a heterogeneous wake. GPU variants require native polarized-kernel availability and equivalence tests.

Implementation: opt-in native tracking control in polarized_scene, with unchanged default for historical profiles; dense diffuse profile explicitly selects [40,10,8] extremum grid (one bound cell per 4x2x2 native optical voxels on the present 160x20x16 grid) and residual ratio tracking. This is an initial engineering choice, not an empirically optimal resolution. Same extinction volume, same spatial phase, same geometry. Build the cloud scene once per condition and reuse it across independent replicate seeds. Report build duration and individual render durations separately. This removes repeated native scene construction without changing the requested sample count or estimator. Add a paired dense heterogeneous conservative Rayleigh cube test at tau=3/10 with global tracking vs local/RRT, continuous unit environment and hidden direct radiance; exact reference Stokes is (1-exp(-tau),0,0,0). Print native timings and replicate Stokes, check both against analytic reference. Combined tracking comparison is a first screening, not isolated attribution of speedup to each feature.

Next: run native admission first; run paired baseline/accelerated dense cloud replays using matched independent replicate seeds and assess per-condition intensity, Q/U and fixed-analyzer rejection with uncertainty, wall clock and memory. Sweep bound-grid resolution only if measured cost warrants it; subsequently adaptive Mueller/spectral integration and precision-based sampling. Do not claim speedups or improved accuracy until measured. Separate source-reconciled and runtime-verified statuses. Actions have not exposed current-commit runs and connector has no dispatch operation. Prior independent Mie sensitivity and discrete angular quadrature numbers in preceding checkpoints lack reproducible executable evidence in the present record; treat them as provisional until reproduced, not as verified numerical results. Native archived broadband directional results remain traceable to run logs. Shared AIRA measurement ledger not updated in this execution; this repository checkpoint is the durable engineering record.


### Continuous illumination and native tracking runtime checkpoint (2026-12-02)

[Baseline continuous-illumination replay 46933622046](https://github.com/ophilar/DustPhysics/actions/runs/46933622046) at 1226d21 and [accelerated replay 46933967848](https://github.com/ophilar/DustPhysics/actions/runs/46933967848) at bcce9dd completed all seven dense optical shards. [Baseline spectral integration](https://github.com/ophilar/DustPhysics/actions/runs/46937037858) and [accelerated spectral integration](https://github.com/ophilar/DustPhysics/actions/runs/46935272840) completed; source run IDs verified in the integration logs, not inferred from workflow checkout SHA. Original two-size cloud, coarse spectral response, reference depths 3 and 10, illustrative isotropic and hemispheric fields. RGB uses flat normalized incident spectrum, LWIR uses Planck-weighted sky/ground. Direct emitter hidden, emission excluded. Maximum common ideal analyzer rejection per channel, computed from the fixed 0/45-degree analyzer Stokes projection:

| View | Reference tau | Illumination | Accelerated R/G/B maxima (%) | Accelerated LWIR max (%) |
|---|---:|---|---|---:|
| 30 m | 3 | isotropic | 50.0065 / 50.0048 / 50.0082 | 50.1847 |
| 30 m | 3 | sky_ground | 50.0112 / 50.0042 / 50.0041 | 50.3714 |
| 30 m | 10 | isotropic | 50.0878 / 50.0862 / 50.0703 | 50.3904 |
| 30 m | 10 | sky_ground | 50.0220 / 50.0220 / 50.0258 | 50.8045 |
| 50 m | 3 | isotropic | 50.0154 / 50.0128 / 50.0198 | 50.0388 |
| 50 m | 3 | sky_ground | 50.0114 / 50.0049 / 50.0070 | 50.0253 |
| 50 m | 10 | isotropic | 50.0096 / 50.0094 / 50.0102 | 50.0356 |
| 50 m | 10 | sky_ground | 50.0114 / 50.0162 / 50.0196 | 50.0227 |

All tested diffuse conditions approach the ordinary 50% attenuation baseline. Do not infer statistical significance from the optimized maximum (positive noise bias), nor infer real-world equivalence across bands from differently specified incident fields. Direct solar plus diffuse radiance is still necessary for the physically relevant mixed illumination case. Baseline and accelerated band means are close, but this is not a formal equivalence test or an accuracy/speedup claim.

[Native admission 46933967846](https://github.com/ophilar/DustPhysics/actions/runs/46933967846) failed one of 14 tests: the global-tracking reference at tau=10 produced I=1.062845 versus exact 0.999955 (absolute tolerance 0.06). Two replicate intensities were 1.020148 and 1.105541; insufficient evidence to distinguish statistical fluctuation from bias. At tau=3 both global and local/RRT passed, I=0.946912 and 0.954077 versus 0.950213, respective paired rendering times 1.688 and 1.607 s (single small fixture, not production benchmark). The tau=10 local/RRT case was not reached. Preserve acceptance tolerance, increase tau=10 sampling from 2x65536 to 4x262144, and use subtests to evaluate both configurations independently. New verification pending. Adaptive Mueller work is deferred until this analytic control is resolved. If the repeated high-sample comparison still fails, investigate native estimator bias rather than loosening the tolerance. Shared AIRA ledger not updated; repository is canonical engineering evidence.


### Adaptive Mueller angular-grid candidate (2026-12-02)

The existing native tabphase_polarized consumes irregular cosine nodes. Added opt-in angular_grid="adaptive" to spatial_phase_medium while preserving uniform as the default for all existing production profiles. The candidate starts with a scattering-angle grid, resolves the largest sphere size parameter, evaluates full Mueller matrices at interval midpoints through the existing miepython evaluator, caches those samples, and bisects intervals accounting for most of the integrated interpolation error. The normalization and exact interpolant asymmetry checks remain; use a half-tolerance screening margin for the empirical midpoint estimator. No scattering approximation, new phase solver, or physical extinction change. The 4x size-parameter initialization and 80% refinement fraction are engineering heuristics, not optimality claims.

Numerical admission compares uniform/adaptive tables against independent dense angular samples for illustrative 1/5 µm spheres, including 470 nm forward scattering and 10 µm LWIR. All six native Mueller entries are checked after native normalization; print measured table sizes, build duration and independent L1 error. Native spatial-mixture admission now exercises the candidate's irregular-node interpolation against exact Mie evaluations. Production dense cloud profiles remain uniform pending this evidence; do not infer speedup from node count. The previous high-sample tracking-test correction ff1cdaa has no visible workflow run yet. Local runtime lacks miepython and Mitsuba, so native tests remain pending. Next: inspect both new numerical and native admissions, compare actual angular accuracy and timing, then choose whether to activate the candidate for dense continuous illumination. Shared AIRA ledger outstanding.


### Verified acceleration and precision-driven sampling pilot (2026-12-02)

[Corrected native tracking admission](https://github.com/ophilar/DustPhysics/actions/runs/46952525528) passed all 14 tests. At tau=10 with 4x262144 samples, global and local/RRT intensities 0.989518 and 0.980007 agree with analytic 0.999955 within the unchanged 0.06 absolute tolerance. Paired render times 17.352 and 14.121 s (18.62% reduction on this fixture); no production runtime speedup implied. [Numerical admission](https://github.com/ophilar/DustPhysics/actions/runs/46953308661) passed 115 tests, including adaptive grid comparison:

| Wavelength / diameter | Uniform nodes | Adaptive nodes | Uniform build s | Adaptive build s | Uniform L1 | Adaptive L1 |
|---|---:|---:|---:|---:|---:|---:|
| 470 nm / 5 um | 16385 | 784 | 0.927055 | 0.050759 | 0.000351812 | 0.000637267 |
| 660 nm / 1 um | 513 | 128 | 0.012505 | 0.004510 | 0.000143452 | 0.000653875 |
| 10 um / 5 um | 129 | 65 | 0.002370 | 0.001736 | 0.000065112 | 0.000457720 |

All independent L1 errors below 0.002; the adaptive table is less accurate than the over-resolved uniform reference, not an accuracy improvement at these settings. Native irregular-grid admission and matched dense replay remain necessary before changing production. At 470 nm the table is 20.90x smaller and construction 18.26x faster in this benchmark.

Added a shared fixed-analyzer pilot uncertainty estimator to monochromatic and band-integrated cloud reports. For replicate i with unfiltered I_i and filtered F_i, estimate r=mean(F)/mean(I), R=100(1-r), and standard error from the sample standard deviation of 100(F_i-r I_i)/mean(I) divided by sqrt(n). Preserve numerator/denominator covariance and integrate spectral Stokes per matched replicate before the ratio; covariance between paired wavelength streams is retained. Report a nominal pointwise 95% Student-t half-width, not an exact nonlinear-ratio confidence bound, simultaneous confidence interval, or interval for the optimized maximum. Zero intensity is undefined; zero observed variance does not authorize stopping. Pilot-only suggested number of independent equal-cost batches uses n*(halfwidth/target)^2, rounded up with at least the present n; the illustrative 0.1 percentage-point precision target is a provisional planning knob, not a user-approved scientific acceptance threshold. Do not combine pilot results into a data-dependent stopping estimator. Next: use archived pilot batch measurements to identify the expensive/high-variance dense conditions, choose a frozen independent production budget, and measure achieved precision. No native adaptive execution policy or accuracy claim yet. Add pure numerical tests for ratio-of-means, covariance cancellation, undefined intensity and invalid inputs; CI pending. Canonical repository documentation updated; shared AIRA ledger outstanding.


### 2026-12-07 — diffuse-screen evidence and convergence restart

Seven archived diffuse-light native shards at 470/520/660 nm and 8/10/12/14 µm, run [47832555486](https://github.com/ophilar/DustPhysics/actions/runs/47832555486), contain 56 completed conditions (2 distances, 2 reference loadings, 2 illumination cases, 7 wavelengths), four seed batches per condition, 8192 samples/pixel. Source snapshot SHA-256 10c1e0e8dbf203b80a06c424df6825857c7175df4e4767ffbace26b297d22b88, physical time 5.99 s; prescribed source and 520 nm reference optical depths 3 and 10. The maximum observed fixed-angle rejection across the visible screen is approximately 50.09%; LWIR approximately 51.21% at 10 µm, 30 m, reference tau 10 and anisotropic sky/ground illumination. These are descriptive selected maxima, not simultaneous confidence bounds, broadband sensor estimates or field calibration. All seven viewer artifact jobs later passed [47837034799](https://github.com/ophilar/DustPhysics/actions/runs/47837034799).

D10 next: exploratory one-factor convergence profiles at the pre-existing 520 nm reference node and the 10 µm LWIR node, reference tau 10, both configured distances and both diffuse illumination conditions. The holdout baseline uses seeds 101–104, then vary grid refinement (2), film refinement (2), phase tolerance (0.0005) and sample count (16384) independently using the same seed set. These settings reuse previously declared target-study refinement levels; they are diagnostic, not an approved numerical acceptance tolerance. All profiles inherit the canonical cloud_diffuse_dense physical configuration. Keep the base-grid reference loading fixed, retain all results, compare fixed angles and absolute linear radiance, and quantify paired seed uncertainty. Directional illumination, real filter/sensor data, temporal/parcel and spectral quadrature convergence remain distinct. Do not claim final scientific acceptance from this screen.

### Diffuse source verification and first convergence results

[Native run 47838016367](https://github.com/ophilar/DustPhysics/actions/runs/47838016367) completed all ten holdout/refinement profiles. At 10 µm, reference tau 10, 50 m and anisotropic diffuse illumination, the 0-degree rejection changes from 50.2798% (0.5 m grid) to 50.8001% (0.25 m grid); at 45 degrees it changes from 49.8529% to 49.2421%. At 30 m with anisotropic illumination, it changes from 51.1880% to 50.9901% at 0 degrees. Film refinement, increased sample count and phase refinement are much less influential in this screen. The sums of image radiances must be normalized by pixel count/solid angle before comparing different film sizes. No approved convergence tolerance is imposed; the observed grid dependence warrants further refinement and physical population controls.

Add independent optically thin Rayleigh and normalized Mie controls, explicit zero-scatter checks (empty and purely absorbing media with hidden emitters), direct-light positive control, and directional plus hemispheric source superposition in the existing native integration suite. The controls use a 1 m cube, tau=.02, horizontal orthographic sensor and one scattering order; reference leading-order integrals come from normalized phase functions and Rayleigh's 90-degree differential cross section. These tests are diagnostics, not an independent dense-cloud solver or a calibrated outdoor illumination model. Native compile-only run 47836818224 succeeded; GPU execution and matched evidence comparison are still required. The instrument gate now admits the explicitly selected CUDA polarized variant and reads its native Mueller row without implicit fallback.

### 2026-12-07 — analytical controls passed; combined-illumination screen

[Native admission 47844199317](https://github.com/ophilar/DustPhysics/actions/runs/47844199317): all 17 tests passed. Directional 90-degree Rayleigh I=0.00113829 and DoLP effectively 1; isotropic thin Rayleigh I=0.0190399 versus leading-order 0.02, hemispheric Rayleigh I=0.0114455 versus 0.012. Mie isotropic and hemispheric I=0.0189143 and 0.0113794, respectively. Pure absorption and empty-medium source-separation controls, direct-light positive control and signed-Stokes source superposition passed. This supports the modeled diffuse cancellation but does not establish outdoor performance. All eight security jobs and the 17 optical replay shards passed at 9b856fa.

Continue grid convergence at 0.125 m at both 520 nm and 10 µm with identical reference loading, seeds and illumination as the archived 0.5/0.25 m cases. Evaluate combined illumination at 0.25 m, both original distances and reference tau 3/10, using the existing anisotropic sky/ground specification plus the existing transverse 45-degree direction. Three explicitly illustrative beam-normal irradiance ratios (0.1, 1, 10 times pi*upper hemispheric radiance) span diffuse- and directional-dominated conditions; these are not measured meteorological inputs. At LWIR the added directional term is a sensitivity source, not assumed solar radiance. Preserve independent seed batches, report no-filter rejection as 0% for nonzero signal, absolute mean radiance and fixed-angle rejection. The previous refinement artifacts remain canonical and reproducible from unchanged profiles; avoid scheduling those ten jobs again on every source edit. Real measured illumination, time dependence, size distributions, band response, further convergence and GPU runtime admission remain separate.

### Time-resolved cloud acquisition

Add explicit native artifact time-label selection to the existing sightline/replay CLI. All twelve positive-time native snapshots are still mass/count audited. A selected earlier frame retains the final audited frame's base-grid reference optical depths and loading multiplier; actual selected-frame optical depths, mass and snapshot digest are reported separately. Thus time evolution is not normalized away by independently resetting the optical depth each frame. The default final-frame behavior and explicit single-snapshot mode remain. First screen native labels 1 and 3 s (physical cloud states 0.99 and 2.99 s), alongside the previously completed label 6 s (5.99 s), at 520 nm and 10 µm, 0.25 m grid and the existing held-out diffuse profile. Keep the same camera geometry, source prescription, reference loading and fixed filter angles. The 0.25 m profile remains a screening model; the 0.125 m refinement and combined-light runs are still being evaluated. Full time-series and measured source validation remain separate.

### 2026-12-07 — mixed-source, time and spatial screening evidence; parcel refinement

[Mixed and fine-grid evidence](https://github.com/ophilar/DustPhysics/actions/runs/47863505385) and [earlier frames](https://github.com/ophilar/DustPhysics/actions/runs/47864383509) completed successfully. At 0.25 m grid, across both distances and reference optical depths 3/10, maximum fixed-angle rejection for beam-normal irradiance relative to pi times sky radiance of 0.1/1/10 was 50.10071/50.49767/52.04357% at 520 nm and 51.02482/52.88638/57.89600% at 10 µm. These are selected screening maxima, not simultaneous confidence bounds or calibrated outdoor illumination. At 10 µm, 30 m, anisotropic diffuse illumination and reference tau 10, mean radiance falls from 825179.5 at 0.25 m to 228022.8 at 0.125 m (W m^-3 sr^-1); fixed 0-degree rejection changes from 50.99008% to 50.45091%. Thus spatial convergence has not been established. Time-resolved 0.99/2.99/5.99 s frames completed with the same final-frame loading reference; at 30 m and 10 µm anisotropic diffuse illumination, 0-degree rejection is 50.6522/51.1654/50.9901%. These effects remain conditional on the numerical parcel population.

The current cell reconstruction assigns a weighted computational parcel to one voxel. At fixed parcel count, halving cell spacing reduces cell volume eightfold and can make the reconstructed cloud excessively sparse; the observed sensitivity is consistent with this hypothesis but does not establish causation. Add an explicit native parcel-rate factor, preserving every physical injection parameter and recording canonical/effective source hashes. Run the next native wake replay with eight times the computational parcel sampling (native injector recomputes multiplicity, physical mass flow unchanged). Use the actual effective source for mass auditing. The original source and archived baseline remain unchanged. The new carrier is rerun using the same reviewed configuration; compare actual carrier provenance and report whether fields match before attributing differences exclusively to parcel sampling. Independently normalized optical depths are not sufficient for a strict parcel convergence claim: compare physical factor-one acquisitions or use an identical externally supplied reference loading multiplier. A matched carrier replay and combined grid/parcel convergence will be needed if results remain sensitive. Do not smooth the field using an invented physical length scale.

### 2026-12-08 — eightfold parcel replay completed; matched physical-loading experiment

[Native wake 47870439698](https://github.com/ophilar/DustPhysics/actions/runs/47870439698) and [optical replay 47875204227](https://github.com/ophilar/DustPhysics/actions/runs/47875204227) succeeded (all eleven vehicle optical jobs). Final native parcel counts: 19,823 in the [original wake](https://github.com/ophilar/DustPhysics/actions/runs/46843580396), 158,445 in the refined wake. Rounded native-log maximum global mass residual remained approximately 1.82e-10 kg; both mass audits passed. For anisotropic diffuse illumination, nominal reference tau 10, 0.5 m grid, fixed 0-degree analyzer, 30 m: visible 520 nm rejection 49.98451% -> 49.98497%, mean radiance 0.386986 -> 0.362480; 10 um external scattering rejection 51.20645% -> 51.30581%, mean radiance 1010592.1 -> 976254.0 W m^-3 sr^-1. At 50 m, 10 um rejection 50.28103% -> 50.51767%, mean radiance 861108.7 -> 830096.3 W m^-3 sr^-1. Original optical reference [47832555486](https://github.com/ophilar/DustPhysics/actions/runs/47832555486). The screening loading multipliers differ (523.3481 vs 523.1977), and carrier equivalence has not yet been established; these comparisons are descriptive, not parcel convergence.

Next experiment: existing optical replay pipeline, both archived sources, 520 nm and 10 um, 0.5/0.25/0.125 m grids, physical loading multiplier one, final audited frame, both distances and existing diffuse illumination, fixed seeds 101–104. Twelve shards; no rerun of the native carrier required. Record carrier field and mesh SHA-256 manifests, absolute mean radiance, fixed-angle rejection and existing uncertainty diagnostics. Compare matching conditions rather than independently normalized optical depths; distinguish carrier mismatch, parcel resolution and voxel resolution. The physical loading test is intentionally not a substitute for dense-cloud convergence. Replay pushes now exercise this focused matrix; the existing automatic wake-triggered and ordinary manual spectral/time screen is retained, with explicit manual parcel-convergence selection. No numerical convergence tolerance adopted without scientific acceptance. Native results pending.

### 2026-12-08 — matched physical-loading results and radiance diagnostics

[Replay 47955682209](https://github.com/ophilar/DustPhysics/actions/runs/47955682209) completed all twelve physical-loading shards and reference replay; numerical references and security audit also passed at 67bd40d. All twelve carrier mesh/field manifests have SHA-256 258e066353ab530e7edf0f21e0339d9151229f4120fe3c20ae29052de82dd36c. Thus the archived fields covered by that manifest are identical. Reference 520 nm tau is 0.01910774 (original) and 0.01911323 (refined). At 30 m, sky/ground diffuse illumination, original versus eightfold population, unscaled physical loading:

| Grid m | 520 nm normalized mean radiance original/refined | 10 um mean radiance original/refined (W m^-3 sr^-1) | 10 um fixed 0-degree rejection original/refined (%) |
|---|---|---|---|
| 0.5 | 0.010353 / 0.009733 | 94462 / 88622 | 50.0513 / 50.0382 |
| 0.25 | 0.007908 / 0.006613 | 71710 / 59105 | 50.0473 / 49.9799 |
| 0.125 | 0.006040 / 0.006759 | 54092 / 58662 | 50.0323 / 50.0322 |

Rejection remains near 50% within the reported nominal pointwise sampling intervals, but radiance remains sensitive, especially at 30 m. At 0.125 m, refined 10 um radiance changes only 0.75% from 0.25 m; visible changes 2.21%; this pair alone does not prove convergence. No physical smoothing scale has been inferred.

Add diagnostics using the current cell assignment: occupied fraction, parcel counts, represented solid volume, and material-volume fraction in singleton cells. Also report nominal batch uncertainty in absolute unfiltered radiance (the relative half-width is invariant to pixel count), separately from rejection uncertainty. Next push matrix uses only the refined archived wake: fine-grid physical-loading baseline, doubled film resolution, doubled samples/pixel, plus the existing matched dense tau=10 holdout and both grid refinements at 520 nm and 10 um. Physical one-factor comparisons and dense grid comparisons are separate; no source or density reconstruction change. Manual parcel-convergence selection retains the original twelve-shard comparison. If radiance differences exceed batch uncertainty, investigate the spatial estimator and camera geometry before changing reconstruction. No scientific convergence tolerance has been assumed. Native execution pending.

### 2026-12-08 — occupancy and camera controls passed; next parcel level

[Native optical replay 47996381800](https://github.com/ophilar/DustPhysics/actions/runs/47996381800) passed all twelve shards. [Numerical references](https://github.com/ophilar/DustPhysics/actions/runs/47996381791), [Mitsuba transport](https://github.com/ophilar/DustPhysics/actions/runs/47996381792), [polarized admission](https://github.com/ophilar/DustPhysics/actions/runs/47996381946) and [security audit](https://github.com/ophilar/DustPhysics/actions/runs/47996381790) passed at 7284465. Published material data workflow 47996381819 failed only its independent CESAM CAD source job: the archived Eurochamp URL redirects to /test, which returns HTTP 404. No replacement source has been qualified.

The refined snapshot contains 132,889 active nonzero parcels. At grid spacings 0.5/0.25/0.125 m, occupied-cell counts are 9,238/28,002/71,700, mean parcels per occupied cell 14.39/4.75/1.85, and represented solid-volume fractions in singleton cells 3.02/9.75/35.69%; total represented solid volume remains 3.126773e-6 m^3. At 30 m, physical loading, anisotropic sky/ground, 0.125 m grid, doubling film width and height changes 520 nm mean radiance by -0.96% and 10 um by +1.25%; doubling spp changes them by -0.13% and +0.14%. The baseline four-batch nominal radiance half-widths are 3.58% and 3.14%; these camera changes are small compared with coarse-to-fine spatial changes. At reference tau 10, 30 m, the refined population's 10 um mean radiance across the three grids is 976146 / 1067167 / 914289 W m^-3 sr^-1, with nominal pointwise relative half-widths 0.22/0.21/0.23%. Fixed 0-degree rejection is 51.3105/51.7876/51.7004%. The corresponding visible mean radiance is 0.362739/0.370385/0.341739 in normalized units; fixed rejection is 49.9948/49.9888/49.9642%. The dense spatial effect exceeds Monte Carlo precision and is nonmonotonic. The occupancy diagnostics support a parcel-resolution hypothesis, not a proof of causation.

Next native wake uses 32 times original numerical parcel rate (four times the archived 8x level); projected ~532k airborne parcels remains below existing one-million-parcel phase-preparation limit. This intermediate factor is a resource-bounded diagnostic rather than a convergence tolerance. Same carrier configuration and mass flux; compare actual carrier hashes and mass gates. The wake-triggered replay uses the existing physical and dense holdout profiles at both wavelengths and all three grid sizes, with the same seed set, views and source conditions. For dense comparisons retain the recorded loading factors and distinguish independently normalized tau from the factor-one comparison. Preserve manual archived 1x/8x comparison and the regular manual spectral/time screen. Do not change spatial reconstruction or claim convergence until the new evidence is evaluated.

### 2026-12-08 — efficiency pass

Preserve seed, spp, cell assignment, optical closure and spectral nodes.
Reuse each native target/background/clean scene across replicate seeds
(the cloud-only path already does so). Reuse the cell material-volume
diagnostic for the maximum loading gate. Integrate the same trapezoidal
spectral response using node weights and one streamed input frame at a
time, avoiding wavelength-by-channel broadcast arrays. Regression compares
signed Stokes results against the original broadcast trapezoid formula.
Floating-point summation order differs; no lower precision is introduced.
The 32x native CFD case completed successfully before this change. Speed
and peak-memory improvements require measured native replay evidence.


### 2026-12-08 — reusable preparation and bounded replicate memory

Reuse exact per-cell size counts between direct sightlines and phase model.
Share a bounded 256-entry in-process Mie properties cache across both
paths; no diameter, refractive-index or wavelength quantization. The
vehicle CLI can render all published wavelength nodes of one mode/profile
with one audit, voxelization and sightline preparation
(--imaging-all-wavelengths); each node remains independently archived.
Existing single-node workflow jobs remain parallel. Replicate means use
one running float64 sum and one read-only disk-spooled raw frame at a time rather than
retaining every replicate in RAM. Raw evidence and seed ordering are
preserved; floating-point accumulation order may differ. Benchmark actual
runtime and peak memory before claiming speedups.


### 2026-12-08 — exact phase cache and independent adaptive confirmation

The acquisition preparation also caches serialized native scalar/Mueller
tables by exact sphere, asymmetry, angular algorithm, resolution,
tolerance and time convention. Default host table payload budget 32 MiB;
LRU eviction, no cached native device objects. Cache statistics are logged.
The adaptive planner consumes completed fixed-seed cloud pilot reports and
an independently supplied configuration; it chooses a common fresh seed
count from both radiance and analyzer uncertainty, subject to explicit
batch bounds. It produces a distinct confirmation profile, never modifies
the reference. Example:

python -m benchmarks.adaptive_cloud_plan --config benchmarks/vehicle-sightlines.json --pilot <pilot-report.json> --mode visible --profile cloud_diffuse_dense --rejection-halfwidth-pp 0.1 --radiance-relative-halfwidth-percent 2 --min-batches 4 --max-batches 32 --seed 20261208 --max-primary-samples <budget> --max-raw-array-bytes <budget> --output confirmation.json --decision decision.json

Run vehicle_sightlines using confirmation.json and the reported confirmation
profile, on the same audited source, and check achieved precision. Pilot
variance estimates do not establish confidence under optional stopping;
pilot observations are excluded from the fresh confirmation estimate.
For a spectral band supply all pilot nodes together to share confirmation
seeds; do not combine a pilot with confirmation results. Example targets
are illustrative, not adopted scientific acceptance thresholds.


### 2026-12-08 — bounded comparison and replay scheduling

Use online paired Welford statistics for every raw Stokes pixel, with the
same simultaneous confidence margin and a single seed pair resident at a
time. Visualization reads individual validated NPY members from disk.
Cloud pilot and broadband integration share full planned-condition and
ordered-seed validation. The generated confirmation profile binds the
original audited snapshot, mode, nodes and native backend/wheel. Pilot
sample-size planning solves the actual Student-t halfwidth inequality for
the minimum common fresh batch count within explicit bounds.

Push replay now runs four vehicle jobs (two physical diagnostics and two
complete screen bands). Full archived regression remains available with
workflow_dispatch full_regression=true (16 jobs, 26 original acquisitions).
Wake and parcel-convergence matrices are unchanged. Complete spectral bands
share one process, native audit, binning and exact caches, retaining one
report/archive per wavelength within a grouped artifact. Grouped artifact
discovery still requires actual complete wavelength reports at integration.
This is a scheduling/resource change, not a change to the scientific grid,
sampling, material or acceptance thresholds. Native time and memory evidence
remain required.

Confirmation reports also record whether each condition meets both requested
precision targets; an exhausted budget is not reported as convergence.


### 2026-12-08 — closure consistency and aggregate budgets

For particle-bearing planetary scenes, recompute the supplied mass-specific
absorption, scattering and asymmetry from the same exact Mie population,
density and material sample. Reject discrepancies beyond 64 binary64
relative ulps rather than silently rendering inconsistent coefficients.
Reuse the aerosol model for one-node validation; exported spectra still
require at least two nodes. Aerosol input JSON and material YAML are bounded
before parsing; population and spectrum limits reuse the planetary limits
of 4096 bins and nodes.

Require explicit primary-sample and raw-array budgets for adaptive
confirmation, covering all planned wavelength, view, loading, illumination
and temperature conditions and the integrated spectral arrays. These bound
primary-ray effort and uncompressed array payload, not native renderer
working memory, stochastic path length, JSON/HTML or archive overhead.
Choose the largest permitted batch count only when predicted precision
cannot be met within the budget. For complete spectral pilots, also plan
from paired integrated linear radiance sums using the same trapezoidal
response as the band integrator; preserve cross-wavelength seed covariance.
Confirmation checks actual spectral precision for that response, excluding
alternative solar weighting from the declared target. Broadband integration
writes each seed's channels immediately to the private spool. Direct
sightline fields are released before imaging starts.

Fresh numerical, integration and device evidence remain required.


### Adaptive numerical precision (proposed)

See [adaptive and validated arithmetic](numerical-precision.md) for the source-reconciled precision architecture, particle scope, reference experiments and acceptance criteria.


### Physical-input correction checkpoint

Prioritize population, spectral response, morphology and illumination over further precision infrastructure. Preserve historical two-size and three-wavelength evidence as exploratory only. The separate `benchmarks/vehicle-dust-source-broad.json` is a literature-constrained sensitivity case (doi:10.1080/02786826.2017.1347251); 40/40/20% of mass in 0.5–10/10–20/20–50 µm, with assumed volume-equivalent diameters and log-uniform mass within each band. This is not a digitized measured size distribution or calibrated entrainment. Existing native injector configuration expands it into fixed diameter bins with conserved mass and parcel rate. Before dense rendering, qualify native phase table and blend resource limits for the increased component count; do not silently collapse sizes. The `--visible-response reference/data/nikon-d5100-response.json` sightline option uses measured 5 nm camera nodes and linearly interpolated Niger k within published support, preserving published mean n and flagging intermediate uncertainties as unknown. Native cloud spectral integration requires matching all response nodes. Compare 5/10/20 nm spectral quadratures and increasing particle-bin counts before scientific acceptance. The source separation in current external-scattering profiles supersedes the historical equilibrium-only LWIR screen. Ground-level spectrum, non-spherical optics, dense native replay and measured validation remain open. No new native evidence claimed.

Broad-population admission: use the existing `scripts/run_vehicle_wake.sh` with `benchmarks/vehicle-dust-source-broad.json` and an explicitly chosen parcel factor. Use the existing sightline CLI with `--imaging-profile cloud_broad_dense --visible-response reference/data/nikon-d5100-response.json --visible-step-nm 5 --imaging-all-wavelengths` for the matching broad artifact. Profile bounds admit up to 24 exact sizes, with a conservative 26-million-value phase-table budget and 4,710,400 bytes of base-grid mixture weights; adaptive angular refinement is a candidate, not a measured guarantee of feasibility or accuracy. The same response can be subsampled at 10/20 nm. Both Mueller table builders now export their normalized interpolants. First run the inexpensive single-scattering diagnostic (not dense-cloud evidence):

```sh
python -m benchmarks.vehicle_population_sensitivity --shortwave reference/data/di-biagio-2019-table4.json --camera reference/data/nikon-d5100-response.json --legacy benchmarks/vehicle-dust-source.json --broad benchmarks/vehicle-dust-source-broad.json --output population-sensitivity.json
````
The diagnostic compares the historical two sizes with 12/24/48/96 diameter classes at equal prescribed mass and performs 5/10/20 nm band quadrature on the same computed Stokes nodes. Signed Q/I is reported separately from unsigned maximum rejection. No fresh transport results or ground-level illumination claims. Freeze additional precision and planetary scope pending physical-model qualification.

### Ground-level and irregular-particle evidence checkpoint

Added ASTM G173-03 400–700 nm reference data (pvlib v0.13.1/NREL provenance). The new `cloud_broad_ground_solar` profile requires explicit `--ground-solar-reference reference/data/astm-g173-visible.json --ground-albedo <assumption>` and uses the published AM1.5 reference zenith and a transverse azimuth. Derive isotropic diffuse sky irradiance from global tilted minus direct projection and Lambertian ground reflection; the closure reconstructs the tilted global spectrum but is not an observed directional sky distribution. Render at physical per-metre spectral radiance; integrate sensor response only, with no second TSIS weighting. Total thermal observed analyzer attenuation is identified separately from external scattering rejection in report metadata and viewer text. Independent Granada-Amsterdam desert-dust laboratory datum at 488 nm, 90 degrees: -F12/F11=0.109 (published span 0.002), F22/F11=0.3575 (span 0.0155). This corresponds to ideal single-scattering maximum attenuation of 55.45%; the strongly non-spherical F22 signature is incompatible with a sphere-only Mueller matrix. Run `python -m benchmarks.measured_dust_polarization --material reference/data/di-biagio-2019-table4.json --measured reference/data/desert-dust-polarization-488.json --legacy benchmarks/vehicle-dust-source.json --broad benchmarks/vehicle-dust-source-broad.json --output measured-comparison.json`. Comparison is an external plausibility check, not morphology-only attribution or validation at matched size/material; native irregular-particle transport and other wavelengths remain open. No new native execution claimed.

Refined the illustrative mass bands against the same Zhao et al. paper's conclusion (approximately 35% between 2.5 and 10 µm, 60% above 10 µm; 20% above 20 µm), leaving approximately 5% below 2.5 µm. Six bins per band preserve 24 exact size classes at the default native admission. The four-band sensitivity diagnostic now uses 16/32/64/128 classes. Earlier three-band model is historical. Both physical diagnostics are included in the existing numerical CI workflow. No new standalone engine or workflow. Ground closure independently checked for positive diffuse values over 400–700 nm at illustrative albedo 0.2; native admission still pending.

Native admission and diagnostic correction: [Numerical run 48090822800](https://github.com/ophilar/DustPhysics/actions/runs/48090822800) passed 189 tests but the new diagnostic called native Mitsuba analyzer routines from the lightweight base environment. The diagnostic now requests the existing analytic global ideal envelope with no fixed-angle analyzer calls; no change to the native instrument implementation. It includes the 24-class default source in its convergence comparison. The next vehicle wake workflow uses the four-band source with 8x parcel sampling, preserves its effective source manifest and routes completed broad artifacts to three admission shards (520 nm diffuse and ground-solar, 10 µm diffuse). Existing historical wake artifacts retain their prior matrix. Broad profiles require a native source manifest with 24 diameter classes. For initial admission use illustrative albedo 0.2 and 10 nm RGB response grid; do not interpret three shards as full bands. Disable redundant TSIS post-weighting for broad profiles. Expand the spectral matrix only after admission and resource measurement. No runtime result claimed.

### Verified population/spectral result and native morphology admission

[Numerical run 48092104282](https://github.com/ophilar/DustPhysics/actions/runs/48092104282), commit 3473254: 190 unit tests and both physical diagnostics passed. [Physical sensitivity artifact](https://github.com/ophilar/DustPhysics/actions/runs/48092104282/artifacts/16182651657), SHA-256 14c1d197718147326f5a4a1314f5b49361e4fc40f808217846dd57b0553659e5. At 90 degrees, flat incident spectrum, integrated ideal envelope at 5 nm: 24 classes R/G/B 53.660/55.314/53.950%; 64 classes 55.273/54.812/55.486%; 128 classes 55.192/54.938/55.626%. The 128-class 10 nm results are 55.244/54.872/55.452%; 20 nm gives 54.805/55.018/55.090%. Historical two-size 470/520/660 nm monochromatic maximum 80.447/66.296/91.374%; 128-class values 56.208/54.885/56.107%. Monochromatic particle quadrature is still sensitive (64-class 470/520 nm 51.111/51.387%); do not treat 24-class native pilot as particle-converged. At 488 nm, historical -F12/F11=-0.4820, 128-class -0.1187, measured +0.109: magnitude agreement does not establish polarization angle or morphology validity. These results are prescribed-source, single-scattering diagnostics only; no dense-cloud claim.

[Native wake 48092104307](https://github.com/ophilar/DustPhysics/actions/runs/48092104307) stopped during apt dependency download/install, before simulation (326 MB required, 12-minute step timeout). Increase bounded install timeout to 90 minutes, overall job to 300 minutes, omit recommended packages, preserve exact OpenFOAM package digest and native execution. No workaround to the native physics. Extend the existing ADDA geometry benchmark with 0.5/1 µm volume-equivalent spheres and fixed-axis oblate/prolate spheroids (ratios 2/3 and 1.5), measured-source 488 nm Niger effective index, two grid resolutions (32,48). Report raw native matrix ratios and Mie signed comparison; no cross-solver sign conversion or random-orientation assumption. This is a morphology sensitivity pilot for the fine fraction; coarse particles and an orientation-averaged nonspherical closure remain open. ADDA execution pending; retain the raw native outputs. No new numerical solver or transport engine.

### Native orientation averaging

ADDA pinned revision 8f550a7 supports `-orient avg <parameters>` directly; source `src/CalculateE.c::SaveMuellerAndCS` writes the averaged Mueller table and `CrossSec` (Qext, Qabs). No new averaging solver. Existing native geometry adapter now selects that contract instead of fixed propagation. For sphere, oblate and prolate 0.5 µm volume-equivalent diameter, use the same 488 nm material and two DDA lattice sizes (16,24), then hold 24 fixed while refining native alpha/beta quadrature. Use full alpha/beta ranges and upstream's documented gamma 0–45 degree symmetry sector for z-axisymmetric shapes. Native logs and raw Mueller matrices retained. Report all-element integrated L1 changes, reciprocity/mirror-symmetry residuals, side polarization and Mie sphere signed M12/M34 convention diagnostics. No production transport closure authorized from these small-particle pilots: require convergence across relevant diameter/shape/wavelength range and a validated renderer convention before reuse. Upstream parameters documented at https://github.com/adda-team/adda/blob/8f550a7786bd4cff5abf3cb2f2180690a08e1157/input/avg_params.dat. Execution pending; no new physical conclusions.

Broadband replay preparation: manual `OpenFOAM artifact optical replay` dispatch with `broad_spectral=true` and explicit successful broad wake `vehicle_run_id`. Use only after the three monochromatic admission shards complete and runtime resources are reviewed. The 10 nm measured camera grid is now configured once in the scene and shared by replay and artifact discovery. Three complete-band jobs (diffuse visible, diffuse LWIR, ASTM ground-solar visible) reuse the existing transport and integration path; no automatic full-band launch on wake completion. Legacy profiles retain their original grids. Archive integration still checks all actual shards; the planner does not establish their numerical quality. Current broad native pilot remains 24 classes. No full-band runtime admission claimed.

Ground-reference sensitivity extension: the existing population diagnostic now reuses the ground-solar closure to weight 90-degree Stokes spectra independently by direct-normal irradiance, isotropic sky radiance and Lambertian ground radiance (illustrative albedo 0.2). Each is peak-normalized separately; do not add these results or infer a sky-integrated directional radiance. Retain flat-spectrum output for comparison. Report signed Q/I and empirical changes in rejection, signed polarization and intensity relative to 128 diameters and 5 nm sampling. Convergence in rejection alone can hide sign reversals and intensity errors. The numerical workflow runs the additional spectral integrations with the same Mie evaluations; native admissions already running are unchanged. The 128-class baseline is a finite numerical reference, not ground truth.

### Verified native morphology and refinement gate

[ADDA run 48095672397](https://github.com/ophilar/DustPhysics/actions/runs/48095672397) completed successfully; [artifact 16184137950](https://github.com/ophilar/DustPhysics/actions/runs/48095672397/artifacts/16184137950), SHA-256 3f976c6d0fe91c7957ff58d89264de5cd8285873576a66a91a66db67213e09d4. At 488 nm, 0.5 µm, grid 24 fine orientation: sphere/oblate/prolate ideal 90° rejection 60.638/56.043/58.297%; S22/S11 0.99961/0.93371/0.89267. Refining orientation alone changes side polarization by 0/0.00136/0.00671; grid 16→24 changed it by roughly 0.018–0.022, so lattice convergence is still inadequate. Sphere integrated M34 L1 mismatch 0.24128 same sign vs 0.01141 opposite sign; this is evidence for a convention difference, not renderer admission. Sphere M12 L1 0.01389 also exceeds proposed 0.01 pilot tolerance. New experiment separates fine lattice 24→32→40 from coarse→fine orientation at 40 and reports empirical gates: 0.01 integrated matrix L1, 0.01 absolute signed side polarization, 2% cross-section efficiency, 0.001 symmetry/reciprocity and 0.01 spherical Mie L1. Gate is reported separately from workflow execution success; larger size runs via existing --diameter-um option (0.5–2 µm) only after pilot resource review. These tolerances are engineering proposals, not measurement uncertainty or production admission. No native renderer convention changed. Native broad wake still executing.
