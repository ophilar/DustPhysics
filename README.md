# DustPhysics

Physics-first research into dynamic particulate media and electromagnetic propagation across wavelengths. Particle transport, scattering and radiative transport precede sensor-specific measurement models.

## Research objective

See the [polarization-assisted visibility research program](docs/research-program.md) for the scientific hypothesis, quantitative acceptance criteria, experiment roadmap and funding-petition deliverables.

## Research reference code

Twelve retained executable checks cover many-particle scattering, reduction bounds, polarization, stochastic transport, Rayleigh scaling, coupled dynamics, population balance, collision kernels, conservative discretization and exact nominal collision enclosures. See [reference](reference/README.md).

```bash
python -m pip install -r requirements.txt
python replay_reference.py
```

## Independent particle/population reference kernels

- `dustphysics.particles`: spherical-particle mass, slip-corrected Stokes relaxation, Brownian diffusion, buoyancy-corrected settling and separate limiting encounter kernels (SI, binary64 screening).
- `dustphysics.population`: exact-rational conservative mass remapping and closed-grid binary coagulation step with explicit positivity and domain checks.

These are restricted reference models. Their numerical and physical validity is separate from the historical witness checks. They do not constitute a validated continuum or electromagnetic simulator.

```bash
python -m unittest discover -s tests
```

## Upstream engine integration

The first cross-solver benchmark uses [miepython](https://github.com/scottprahl/miepython) and [ADDA](https://github.com/adda-team/adda) rather than new electromagnetic solvers. Install current Python dependencies from requirements.txt. Native engines are tracked as pinned upstream Git submodules; review new upstream revisions before updating the recorded gitlinks. See [engine ownership](docs/engine-ownership.md). The CLI takes explicit physical parameters, mesh resolutions, iterative tolerance, time budget and absolute/relative comparison budgets. It stops after two successive grid resolutions meet the Mie reference budget, or reports failure at the supplied limit. It retains raw solver output, executable hash, commands and every measured discrepancy.

```bash
python -m benchmarks.sphere --help
```

Scope: homogeneous spheres in a lossless host, extinction/absorption/scattering efficiencies only. Agreement is empirical and does not certify irregular particles or dependent scattering. Run the upstream ADDA build and integration gate with `scripts/verify_adda.sh adda-evidence` (requires a C/Fortran toolchain and FFTW development headers). Source provenance and build logs are retained. General cross-DDA validation already has published prior art (doi:10.1016/j.cpc.2026.110172); no novelty claim.

## First CFD-to-optics coupling

Install current OpenFOAM source build dependencies (https://openfoam.org/download/source/software-for-compilation/), then run `scripts/build_openfoam.sh <parallel-jobs>`. The case runner loads the identical upstream environment. Run the unchanged upstream injectionChannel case and export its latest legacy parcel cloud:

```bash
scripts/run_openfoam_case.sh new-case
python -m benchmarks.cloud_optics --help
```

The optical adapter uses the native VTK reader and the existing Mie backend. Supply the exported parcel VTK file, explicit representative volume in m³ and a JSON material spectrum (array of records with wavelength_m, n, k). It computes number-weighted extinction, scattering and absorption coefficients in m⁻¹. Alternatively, provide `--grid grid.json` instead of `--volume-m3` for a sparse Cartesian coefficient field, with explicit origin_m, spacing_m and shape. Out-of-grid parcels are rejected; empty cells have zero coefficients within the supplied cloud. Identical single-sphere cases are evaluated once per spatial snapshot without approximate binning. The example CFD case is a transport benchmark, not calibrated mineral dust. Legacy export uses float32; the adapter is for this older MomentumParcel format, not the newer OpenFOAM Lagrangian mesh format. No spatial averaging validity, dependent scattering or experimental validation is implied.

## Independent DDA cross-check

Install the pinned benchmark tooling with `python -m pip install -r requirements-dda.txt`. Obtain the current DDSCAT source from https://ddscat.wikidot.com/ and build it following its bundled guide; use the already built current ADDA executable.

```bash
python -m benchmarks.dda_crosscheck --help
```

The cross-check uses upstream dda-bench and ddscatcli for execution and extraction. Both engines must produce finite results and separately satisfy the explicit absolute/relative Mie budget. The selected sphere material comes from the upstream benchmark's dielectric table. Raw outputs, inputs, package versions and binary hashes are retained. This is not a reproduction of the paper's modified-engine floating-point equivalence experiment. Run `scripts/verify_ddscat.sh dda-evidence` to fetch the reviewed official source archive and verify its recorded SHA-256, compile DDSCAT and ADDA, and execute the native comparison. Native DDSCAT build and ADDA–DDSCAT–Mie comparison passed ([evidence](https://github.com/ophilar/DustPhysics/actions/runs/46485440030)).

## Radiative-transport interface

Install the pinned Mitsuba package with `python -m pip install -r requirements-transport.txt`. The `dustphysics.transport` module consumes the spatial coefficient report, maps extinction and single-scattering albedo into native Mitsuba volume plugins, and constructs a heterogeneous medium with an explicitly supplied phase function. One wavelength at a time uses scalar optical coefficients; no RGB spectral inference or unvalidated phase function is provided. Nearest-neighbor cell reconstruction preserves the piecewise-constant coefficient field, subject to the upstream float32 representation.

```bash
python -m unittest discover -s integration -p test_transport.py
```

This verifies the native volume/medium interface. A native volpath render of a two-layer absorbing slab passed its Beer–Lambert benchmark. Scalar spatial Mie phases and real-cloud replay passed. Polarized Mie Mueller matrices passed physical admissibility checks; polarized propagation remains separate.

The `dustphysics.phase.mixture_phase` adapter supplies native `tabphase` dictionaries from scattering-cross-section-weighted Mie sphere mixtures. It refines a nested uniform cosine grid until normalization, first-moment and successive-table differences meet an explicit tolerance. These are empirical diagnostics; no rigorous interpolation certificate is implied. A single mixture table is appropriate only where the scattering-weighted population is spatially uniform; polarized and dependent scattering require distinct physical models.

For spatially varying size populations, `dustphysics.spatial_phase.native_spatial_medium` couples each exact diameter's Mie phase to Mitsuba's native spatial blend weights. Supply explicit angular tolerance, nested resolution limits, maximum exact-size components and maximum dense weight bytes. This is scalar independent scattering; a dense weight field per internal tree node can be expensive for many unique diameters. The storage budget covers those fields, not total renderer memory.

## Macroscopic cloud scaling

`dustphysics.cloud_scale` uses discrete mass fractions and diameter number densities, without allocating individual particles. `bulk_optics_from_counts` shares the parcel optical coefficient kernel. Run `python -m benchmarks.cloud_scale --output cloud-scale-evidence.json`. Optical thickness and microscopic crowding are distinct. Counts are expected populations; independent scattering and homogeneous paths are explicit assumptions.

## Formal verification

Install [elan](https://github.com/leanprover/elan) using its official instructions, with Git, curl, Bash and Python 3 available. Run:

```bash
./verify.sh
```

The runner resolves the reviewed Mathlib commit in lakefile.toml and its required Lean toolchain. Update that revision explicitly after review. It records resolved commits, toolchain, manifest, source hashes, compiler output and axiom reports in evidence/ for replay. The original six scalar identities passed kernel and axiom checks. The expanded suite also checks the quadratic bias bound, finite aggregation of count/mass preservation, and sufficient positivity for explicit updates; consult the latest workflow for evidence. Historical reference checks are not general mathematical or physical validation.

All fifteen previous obligations passed Lean kernel and transitive axiom checks. Nine additional macroscopic population and direct-transmission obligations passed ([24 total](https://github.com/ophilar/DustPhysics/actions/runs/46616325375)). See [consolidated evidence and restart](docs/engine-ownership.md#2026-12-01-consolidated-verification-and-restart).

See [engine ownership](docs/engine-ownership.md) for native coupled-cluster evidence, empirical numerical budgets and physical limitations. Sensor models remain downstream.

## Security and dependency updates

Use reviewed exact releases and native Git revisions. Update these explicitly with numerical regression and vulnerability checks. Dense scalar optical arrays have a default 512 MiB allocation budget; native renderer memory is separate. Linux x86-64 CI uses the reviewed wheel hashes under `locks/`. Install using `python -m pip install --require-hashes --only-binary=':all:' -r locks/base.txt` (CPython 3.14); select `dda`, `transport`, or `test` as needed. CARLA and Eradiate use CPython 3.12. For other platforms, resolve and audit platform-specific wheel hashes before trusted execution. Review dependency updates against the direct requirements and regenerate the affected hash locks together; never update a lock automatically merely because an upstream release exists.

The Ubuntu 24.04 amd64 OpenFOAM package is pinned by version and independently corroborated SHA-256 in `locks/openfoam-noble-amd64.txt`. CI installs only the matching package; it does not import a new third-party APT signing key. DDSCAT's archive digest is anchored to the successful native comparison run 46485440030. Refresh these trust anchors explicitly; never accept a hash or key obtained from the same unreviewed download merely because it matches.
