# Engine ownership and improvement roadmap

Upstream engines own their solvers. DustPhysics owns physical coupling, data contracts, regime selection, independent validation, measurable improvements and orchestration. Extend upstream implementations rather than maintaining local copies; submit upstream improvements when appropriate. Retain original mathematical witnesses as independent test oracles, not production solvers.

| Capability | Authoritative implementation | Status |
|---|---|---|
| Single-sphere scattering | miepython (Python package) | Executed by numerical tests |
| Arbitrary particle scattering | ADDA (submodule) | Upstream build and Mie smoke benchmark passed |
| Independent DDA comparator | DDSCAT (official release archive) | GitHub repository is documentation only; official source acquisition and adapter pending |
| Fluid/particle transport | OpenFOAM-dev with matching ThirdParty-dev | Upstream injectionChannel runner and legacy VTK parcel adapter implemented; source build and runtime gate added |
| Population dynamics | OpenFOAM models to be assessed; exact-rational local reference retained | Do not promote duplicate solver |
| Full-wave propagation | Meep candidate | Defer dependency until defined benchmark |
| Radiative transport | libRadtran/Eradiate candidates | Assess spectral scope and interfaces first |
| Sensor response | downstream MAVS and other sensor engines | Deferred |

Submodule gitlinks record a source snapshot as required by Git, not a fixed dependency policy. Refresh selected upstream branches before builds. Record actual engine revisions and executable hashes per run. Python packages are resolved from their current releases. Never silently substitute another engine or model after a failure.

ADDA and OpenFOAM upstream sources retain their own licensing; the repository does not relicense third-party code. DDSCAT official project identifies the source as GPL; obtain it from https://ddscat.wikidot.com/ and retain the original license. The GitHub documentation-only repository is not an engine and is removed from the submodule inventory. No upstream fork or code modification is necessary yet.

## Acceptance sequence

1. Build ADDA from refreshed source and reproduce Mie efficiencies with the recorded smoke case and explicit absolute/relative budgets. The smoke tolerance is an engineering integration threshold, not a physical accuracy requirement or convergence certificate.
2. Run the upstream injectionChannel case and establish transport/conservation evidence; legacy parcel export adapter implemented from upstream writer and MomentumParcel field contract. Source-build integration workflow added; real case execution pending.
3. Compare independent DDA results for shared geometry/material inputs; establish agreement across size/wavelength regimes before evaluating adaptive improvements.
4. Define a common particle-state interface and spectral scattering/transport interface from observed engine inputs and outputs, preserving coherence/polarization where required.
5. Compare proposed improvements against the unmodified upstream baseline on accuracy, conservation, runtime and memory; report regressions and uncertainty.

Do not add parallel production solvers or dependencies ahead of an identified integration need.
