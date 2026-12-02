# Research program: polarization-dependent acquisition of vehicle-raised dust

## Current primary scope (user correction, 2026-12-02)

Characterize acquisition of the dense dust cloud itself at 30 and 50 m with RGB and LWIR. The target-detectability experiments below are retained as secondary historical evidence, not the primary objective or funding criterion. No target behind the cloud is required. Compare conventional intensity, fixed linear analyzers, complementary linear channels, four-angle linear Stokes reconstruction and ideal circular channels. Quantify spatial intensity, signed cloud-versus-clean contrast, DoLP, AoLP, circular polarization and selective contrast change after removing ordinary 50% attenuation. Use the same archived physical loading across bands. Start with direct solar-scattered visible radiance and isothermal dust emission plus ambient LWIR radiance; separate source-only emission from observed contrast. At equilibrium with isotropic ambient the total thermal field is unpolarized and the cloud has zero contrast even if its isolated emitted field is polarized. The current source-only experiment omits vehicle/ground geometry, nonuniform temperatures, active illumination and polarized detector nonidealities. These are future physical validation stages. Existing 660 nm target findings must not be interpreted as dust-cloud acquisition results.

Implement a common spectral response operator integrating Stokes before DoLP/AoLP or analyzer metrics. The first RGB screen uses measured Nikon D5100 response at 470/520/660 nm and flat normalized illumination, with truncated three-node quadrature; this is not a full broadband camera simulation. LWIR uses an explicitly ideal flat energy response at 8/10/12/14 µm; detector response and finer spectral convergence remain open. Report source, units and exact nodes. Preserve raw spectral and integrated Stokes arrays, replicate variability, and signed contrast. Add realistic spectral illumination, calibrated camera response, angular/spatial/temporal convergence and additional particle populations before experimental petition. No equipment recommendation or target ranking is part of the primary result.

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
