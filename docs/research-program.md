# Research program: polarization-assisted visibility through vehicle-raised dust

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
