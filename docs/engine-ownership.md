# Engine ownership and improvement roadmap

Upstream engines own their solvers. DustPhysics owns physical coupling, data contracts, regime selection, independent validation, measurable improvements and orchestration. Extend upstream implementations rather than maintaining local copies; submit upstream improvements when appropriate. Retain original mathematical witnesses as independent test oracles, not production solvers.

| Capability | Authoritative implementation | Status |
|---|---|---|
| Single-sphere scattering | miepython (Python package) | Executed by numerical tests |
| Arbitrary particle scattering | ADDA (submodule) | Upstream build and Mie smoke benchmark passed |
| Independent DDA comparator | DDSCAT (official release archive) | GitHub mirror holds older compressed releases, not current buildable source; official site identifies 7.3.4 (2025-05-05); cross-check adapter uses upstream dda-bench and ddscatcli; official source discovery, build and native ADDA–DDSCAT–Mie comparison passed ([evidence](https://github.com/ophilar/DustPhysics/actions/runs/46485440030)) |
| Fluid/particle transport | OpenFOAM-dev with matching ThirdParty-dev | Upstream injectionChannel runner and legacy VTK parcel adapter implemented; native source build and injectionChannel case passed ([evidence](https://github.com/ophilar/DustPhysics/actions/runs/46473574511)) |
| Population dynamics | OpenFOAM models to be assessed; exact-rational local reference retained | Do not promote duplicate solver |
| Full-wave propagation | Meep candidate | Defer dependency until defined benchmark |
| Radiative transport | Mitsuba (native Python package); libRadtran/Eradiate candidates | Native scalar heterogeneous volume, Beer–Lambert slab and adaptive phase tests passed; local phase blend integration passed |
| Sensor response | downstream MAVS and other sensor engines | Deferred |

Submodule gitlinks record a source snapshot as required by Git, not a fixed dependency policy. Refresh selected upstream branches before builds. Record actual engine revisions and executable hashes per run. Python packages are resolved from their current releases. Never silently substitute another engine or model after a failure.

ADDA and OpenFOAM upstream sources retain their own licensing; the repository does not relicense third-party code. DDSCAT official project identifies the source as GPL; obtain it from https://ddscat.wikidot.com/ and retain the original license. The GitHub archive mirror is not a current buildable source tree and is removed from the submodule inventory. No upstream fork or code modification is necessary yet.

## Acceptance sequence

1. Build ADDA from refreshed source and reproduce Mie efficiencies with the recorded smoke case and explicit absolute/relative budgets. The smoke tolerance is an engineering integration threshold, not a physical accuracy requirement or convergence certificate.
2. Run the upstream injectionChannel case and establish transport/conservation evidence; legacy parcel export adapter implemented from upstream writer and MomentumParcel field contract. Initial source-build workflow failed at environment startup, with a pipeline masking the failure; strict build checks and a shared upstream environment loader now added. Second source build reached compilation but failed for missing FlexLexer.h; libfl-dev added. Native simulation and VTK export completed (81,749 parcels at 0.1 s); artifact replay verifies mass and native optics without rebuilding OpenFOAM.
3. Compare independent DDA results for shared geometry/material inputs; establish agreement across size/wavelength regimes before evaluating adaptive improvements.
4. Define a common particle-state interface and spectral scattering/transport interface from observed engine inputs and outputs, preserving coherence/polarization where required.
5. Compare proposed improvements against the unmodified upstream baseline on accuracy, conservation, runtime and memory; report regressions and uncertainty.

Do not add parallel production solvers or dependencies ahead of an identified integration need.

Spatial optics reuse identical Mie evaluations across cells within a single snapshot. Exact case keys avoid approximate size/material binning. Regression tests check actual solver call count and unchanged coefficients; artifact replay measures actual solver-call reduction and wall time on the real OpenFOAM cloud.

For DDA-to-DDA comparisons use upstream dda-bench (https://github.com/Argencle/dda-bench; DOI 10.5281/zenodo.18836855) and its ddscatcli dependency (DOI 10.5281/zenodo.17493074). DustPhysics owns the independent Mie acceptance budget and provenance. The existing ADDA–Mie refinement benchmark remains a separate validation objective. Do not reproduce upstream parameter editing or output extraction. Stock engines are compared to the physical sphere, not to the published patched-engine matching-digit results (DOI 10.1016/j.cpc.2026.110172).

Mitsuba owns the heterogeneous medium and transport algorithms. DustPhysics transfers extinction and single-scattering albedo into native volume objects (no custom ray marcher), with explicitly selected phase functions and a scalar channel per physical wavelength. Test axis order, origin, cell spacing, zero density and optical balance against the real upstream plugin before adding sensor-independent observables.

Spatial phase coupling uses one adaptive tabphase per exact scattering sphere, with balanced native blendphase nodes and spatial conditional cross-section weight volumes. Component-count and dense weight-storage budgets are explicit; no automatic size quantization. Native local-PDF and coefficient consistency tests added. Polarization, particle correlation and non-spherical transport remain separate regimes.

The real injectionChannel export contains 54,498 unique diameters. A native phase node per diameter is intentionally budget-limited. The reference replay uses a hypothetical scalar material at 4 mm on a Cartesian audit grid, not calibrated dust; it checks native mass, exact optical cache parity, and native Mitsuba extinction field queries. Dense-flow and independent-scattering applicability remain distinct questions.

Real-cloud optical replay passed ([run](https://github.com/ophilar/DustPhysics/actions/runs/46489324435)): 81,749 parcels, 54,498 exact diameters, 75 occupied cells; native/export mass 0.0118114/0.011811407120330209 kg; Mie calls 80,971 to 54,498 and wall time 10.58 to 6.99 s with identical coefficients. This is snapshot mass consistency, not a global conservation proof. Max local solid fraction 0.05565; independent scattering is an explicit hypothetical closure, not established for the dense case. New cell-mixture representation reuses exact sphere angular tables and combines them on nested grids; bounds native phase component count by scattering cells, without diameter quantization. Native equivalence and real-cloud compression measurements pending.

Compressed real-cloud replay passed ([evidence](https://github.com/ophilar/DustPhysics/actions/runs/46516225967)): 54,498 to 75 native leaves; dense weight field 23,542,704 to 31,968 bytes; maximum sampled normalization error 8.861835698592557e-8. Native exact-size/compressed equivalence passed on the small test cloud. This is storage for weight fields, not total renderer memory. The real-cloud closure remains hypothetical. 

Polarization interface: use miepython's native Mueller phase matrix with explicit harmonic time convention and the same scattering-cross-section weights as scalar mixtures. Normalize M11 over solid angle and retain differential scattering coefficients and circular-polarization signs. No polarized transport, basis rotation, or dependent-scattering claim is made yet. Tests check scalar parity, optical balance, Stokes-cone preservation, convention signs and restoration.

Native polarized Mie tests passed ([numerical evidence](https://github.com/ophilar/DustPhysics/actions/runs/46517744303)). Mitsuba tabphase is scalar; do not substitute it for a polarized Mueller transport implementation. Native ADDA fixed-orientation ellipsoid and separated two-sphere benchmarks added with three resolutions, full raw Mueller output, sphere-Mie intensity check, and pair comparison against two uncoupled constituent Mie cross sections. Pair difference includes coherent interference as well as electromagnetic coupling; no universal dependent-scattering correction is inferred. Verification pending.

Native fixed-orientation ADDA geometry gate passed ([evidence](https://github.com/ophilar/DustPhysics/actions/runs/46518459908)): sphere angular L1 error 0.004755 against Mie, prolate successive-grid angular L1 0.003240, pair successive-grid angular L1 0.004825. Pair at center separation 1.25 diameters had 11.805% higher scattering than two incoherent isolated constituents. New reference separates coherent interference from changes in local excitation: translated isolated-sphere amplitudes give an uncoupled coherent far-field baseline, explicitly not a self-consistent Maxwell solution. New native separation sweep uses 1.25, 2 and 3 diameters; native/coherent residual still includes discretization error and is not a validated ensemble closure. Verification pending.
