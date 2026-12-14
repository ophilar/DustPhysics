# DustPhysics

**Computational particulate physics, atmospheric aerosols and polarized radiative transport.**

DustPhysics combines native fluid and particle simulations with optical properties, spatial reconstruction, and visible/long-wave infrared (LWIR) radiative transport. Applications include mineral dust clouds, planetary aerosols, prescribed atmospheric storm evolution and optical instrument studies.

## What it does

- **OpenFOAM:** carrier flow, particle motion, deposition and mass conservation.
- **Mie / ADDA / DDSCAT:** particle optical properties and independent scattering checks.
- **Eradiate (Mitsuba):** 3D multiple-scattering, full-Stokes polarized imaging and isothermal thermal radiation.
- **Analysis:** optical depth, spectral response, filter rejection and uncertainty.

The primary metric is the percentage of scattered radiation rejected by one fixed filter. An ideal linear filter rejects 50% of unpolarized light; polarization can increase that rejection.

## Quick start

Recommended: Ubuntu 24.04 x86-64 (or a suitable Linux environment on Windows), Git, Python 3.12 for optics, and Python 3.14 for the base numerical tests. An NVIDIA GPU is useful for the experimental CUDA renderer.

```bash
git clone https://github.com/ophilar/DustPhysics.git
cd DustPhysics
python3.14 -m venv .venv-test
source .venv-test/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r locks/test.txt
python -m unittest discover -s tests
deactivate

python3.12 -m venv .venv-optics
source .venv-optics/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r locks/eradiate.txt
python -m unittest discover -s integration/eradiate -v
```

Use separate environments for the two Python versions and for stock Mitsuba versus Eradiate. For other platforms, review and regenerate platform-specific wheel hashes. The numerical suite can run on Windows; the reviewed OpenFOAM package and experimental Eradiate CUDA wheel run in a Linux environment on the same host (Linux, WSL or a Linux container). Use the same case scripts and wheel admission checks in each environment. The selected native backend and rendering variant are explicit; no fallback changes the physics. Run OpenFOAM carrier cases as a non-root user, including inside containers, so the upstream dynamic boundary-code guard stays enabled.

To run the preserved native carrier and particle simulation locally, load the reviewed OpenFOAM environment and use `bash scripts/run_carrier_case.sh native-particle-evidence run 2 packaged benchmarks/vehicle-dust-source-broad.json 1` (choose available cores, backend and numerical parcel factor explicitly). The [native particle workflow](.github/workflows/native-particle.yml) is on demand. Optical replay uses either freshly generated local snapshots or an explicit retained successful run selected in [foam-replay.yml](.github/workflows/foam-replay.yml); no historical artifact is a default prerequisite. See [engine ownership](docs/engine-ownership.md) for CUDA qualification.

For a controlled exact-storage comparison, repeat the same `benchmarks.vehicle_sightlines` native imaging command with the same audited snapshot, material, profile, seeds, renderer variant and reviewed source-built wheel. Add `--imaging-sparse-transfer-bytes <positive-byte-budget>` only to the sparse run; choose new evidence output paths for both. Use a diagnostic profile with global tracking (no local extrema) in both runs. The sparse case uses the existing level-zero diameter counts, not smoothed or coarsened populations. The report identifies storage and records model preparation time, coefficient/index array bytes, phase-weight bytes (dense field storage versus sparse transfer rows), optical transfer bytes, and existing scene-build/render timings. These byte counts are not peak RSS or VRAM. Compare the same Stokes observables and independent replicates before drawing performance conclusions. Native temperature sources retain the same cell assignment and exact LTE source. Actual CUDA and archived-plume comparisons remain experimental.

For certified particle collision calculations, use the separately hash-locked Arb profile and the [numerical precision operator example](docs/numerical-precision.md#certified-particle-api).

## Atmospheric storm experiments

Three new example configurations use the same aerosol and native spherical transport engines: **Arrakis-inspired desert world**, **Mars analog**, and **terrestrial mineral aerosol episode**. All planetary dimensions, material indices and time-dependent column masses are illustrative inputs, not measurements or fictional canon.

```bash
python -m benchmarks.dust_storm --config benchmarks/dust-storm-scenarios.json \
  --name arrakis --output arrakis-storm
python -m dustphysics.planetary_scene --scene arrakis-storm/scene_002.json \
  --optics arrakis-storm/optics.json --output arrakis-peak --variant scalar_mono_polarized \
  --seed 113 --max-samples 1000000 --max-stokes-bytes 10000000
```

The preparation command writes a conserved radial density field for each declared time, a shared Mie optics file, and vertical optical-depth/direct-transmission diagnostics. The second command performs native multiple-scattering full-Stokes rendering of one snapshot. Select `mars_analog` or `terrestrial_desert` for the other scenarios. The model prescribes mass-column evolution; it is a global radial approximation, not a prediction of winds or storm formation. Native rendering must be qualified independently.

## Visualizations

| Output | Where to view it |
| --- | --- |
| 3D airflow and carrier-flow | OpenFOAM case in ParaView |
| Dust particle clouds over time, diameter and velocity | `VTK/lagrangian/` in ParaView |
| Visible/LWIR intensity and Stokes I, Q, U, V | `stokes.npz` image arrays |
| Linear polarization degree and angle, circular components | `stokes.npz` maps |
| Ideal linear filter images at 0°, 45°, 90°, 135°, cloud contrast and filter-specific changes | `stokes.npz` maps |
| Optical depth, direct transmission, mass balance and filter rejection | JSON reports, suitable for plotting |

For a complete cloud replay, generate an offline interactive HTML viewer and open it in your browser:

```bash
python -m benchmarks.view_cloud --evidence vehicle-imaging-evidence --output viewer.html --max-archive-bytes 268435456
```

Each condition expands into full-Stokes and filter images with common intensity scales and rejection tables. The optical replay workflow also creates this viewer from complete particle evidence. For individual image arrays, use NumPy and Matplotlib:

```python
import numpy as np
import matplotlib.pyplot as plt

with np.load("stokes.npz", allow_pickle=False) as data:
    key = next(k for k in data.files if k.endswith("_intensity"))
    plt.imshow(data[key], cmap="inferno")
    plt.colorbar(label="Radiance")
    plt.title(key)
    plt.show()
```

The example uses a cloud acquisition archive. Use ParaView separately for native 3D flow and particle evolution.

### Native particle heat-transfer qualification

Run the upstream dry-solid thermoCloud reference using the existing native
runtime (and reviewed optics Python environment):

```bash
bash scripts/run_thermal_particle_case.sh thermal-particle-evidence packaged
```

Use `source` for the pinned source build. The native particle workflow has a
`thermal_only` option. The fixture audits actual exported temperature and
emissivity, not prescribed temperatures from the existing plume. Full
thermodynamic plume coupling remains a separate qualification gate.

### Unified plume recording (experimental)

The existing native audit and image archive can be replayed together using
`python -m benchmarks.record_plume`. This adapter consumes rather than
recomputes simulation and camera results. It requires a separately reviewed
Rerun SDK 0.46.1 installation in the optics environment. The reviewed
Linux x86_64 Python 3.12 candidate lock is `locks/rerun.txt`; qualify via
security and native recording CI before adopting it.
Use `--artifact` for the native dust case, `--mass-audit` for its audit,
`--config benchmarks/vehicle-sightlines.json`, and repeat `--evidence`
for completed cloud image directories at actual loading. For example:

```bash
python -m benchmarks.record_plume --artifact native-particle-evidence-dust \
  --mass-audit native-particle-evidence-dust/mass-audit.json \
  --config benchmarks/vehicle-sightlines.json --output plume.rrd \
  --evidence vehicle-imaging-evidence --max-points 1000000 \
  --max-archive-bytes 268435456 --max-frame-bytes 16777216 \
  --parcel-display-radius-m 0.02
rerun plume.rrd
```

Particle glyphs show computational parcels, not microscopic grain sizes.
The recording displays a bounded ray-marched solid-volume-fraction field
and archived monochromatic or integrated RGB/LWIR images with raw Stokes
arrays. The finest aligned dyadic display resolution within `--max-voxels`
is selected once for all frames. Display metadata records physical solid
volume before float16 encoding and clipping/underflow diagnostics. Repeat
`--evidence` for canonical `cloud_band_integration` output directories as
well as monochromatic acquisitions. For RGB use an explicit fixed
`--rgb-white` in the archived channel units. The fixed `--density-alpha-reference` defines the display range, not
physical extinction. Missing camera frames are cleared; empty density
frames record zero volume.
Generate a coarse native preview and its recording in one command with the
same audited broad 24/64-size-class plume and material inputs used by
`vehicle_sightlines`:

```bash
python -m benchmarks.plume_mvp --artifact native-particle-evidence-dust \
  --mass-audit native-particle-evidence-dust/mass-audit.json \
  --config benchmarks/vehicle-sightlines.json \
  --shortwave reference/data/di-biagio-2019-table4.json \
  --longwave longwave-evidence/source.zip --output plume-preview \
  --max-primary-samples 30000000 --max-raw-array-bytes 536870912 \
  --rgb-white 1e-8
rerun plume-preview/plume.rrd
```

This illustrative budget and white level are user-adjustable. The default
renders the final state only and plays all audited plume states; request
`--all-frames` with larger explicit aggregate budgets for every camera frame.
The RGB preview is external scattered radiance, not a photographed scene.
Native plume playback and physical image convergence still require validation. Vehicle geometry is deferred to possible future CARLA or
other simulator integration. The adapter does not change physical source loading or
replace the existing ParaView/HTML tools.

## Setup with a coding agent

Copy this into a coding agent with terminal access:

> Set up https://github.com/ophilar/DustPhysics on this PC. Read README.md, docs/research-program.md, docs/engine-ownership.md and the relevant GitHub workflows. Inspect OS, CPU, RAM, GPU, drivers, disk space and existing installations first. Use one repository checkout on main, pinned native sources and hash-locked dependencies; keep required Python environments isolated. Prefer the GPU where its native physics has been verified; otherwise use the explicit CPU reference. Run numerical and native tests, generate or explicitly select audited particle snapshots, and produce the existing scientific plots and ParaView views. Compile and test the CUDA variant if supported, preserving CPU/GPU equivalence and provenance. Never fabricate results, weaken tests, silently fall back or overwrite user data. Report exact commands, measured results, evidence paths and genuine blockers. Continue autonomously through safe reversible steps; ask before privileged installation or destructive changes.

## Research status

CPU numerical and native polarized imaging tests have passed; native case and optical replay have historical qualification evidence. CUDA is experimental; successful compilation and real-device equivalence are required before promotion. The prescribed dust source, illustrative geometry and independent-particle scattering are research assumptions; real-world calibration remains separate.

[Physical theory](docs/theory.md) · [Research program](docs/research-program.md) · [Adaptive arithmetic roadmap](docs/numerical-precision.md) · [Engine ownership and evidence](docs/engine-ownership.md) · [Reference checks](reference/README.md) · [Security review](docs/security-review.md) · [CI results](https://github.com/ophilar/DustPhysics/actions)

### Experimental adaptive plume pipeline

Keep the existing dense acquisition as the reference. Use one reviewed native
Eradiate wheel for every comparison; the sparse backend and local DDA have
passed synthetic CPU fixtures, not full plume/device acceptance. All new
options below are explicit opt-ins to the existing `benchmarks.vehicle_sightlines`
command, not alternative physics engines.

| Purpose | Additional arguments |
|---|---|
| Exact sparse storage | `--imaging-sparse-transfer-bytes BYTES` |
| Reconstruct once | Above plus `--imaging-reconstruction-config SPEC.json --imaging-fluid-mesh MESH.vtu --imaging-hierarchy-dir FIELDS` |
| Reuse identical reconstructed populations | Sparse storage plus `--imaging-reuse-hierarchy FIELD.json --imaging-hierarchy-sha256 SHA256 --imaging-max-hierarchy-bytes BYTES` |
| Experimental sparse local tracking | Sparse storage plus `--imaging-sparse-majorant-config MAJORANT.json` |
| Progressive acquisition | `--imaging-progressive-config PROGRESSIVE.json` on a cloud pilot profile |
| Display the archived hierarchy | Existing `benchmarks.record_plume` command plus `--hierarchy-directory FIELDS --max-hierarchy-bytes BYTES --max-hierarchy-updates UPDATES` |

Use the existing reviewed wheel arguments for sparse imaging. Reconstruction
requires a caller-reviewed conforming native fluid mesh with the exact mesh
and native log SHA-256 identities. For a fresh completed static dust case,
load the same reviewed OpenFOAM environment and export the original internal
mesh (no carrier fields required):

```bash
python -m benchmarks.export_fluid_mesh --case native-particle-evidence-dust \
  --output fluid-mesh-evidence --max-source-bytes SOURCE_BYTES \
  --max-vtu-bytes VTU_BYTES --max-cells CELLS --max-points POINTS \
  --check-timeout-s SECONDS
```

Replace the uppercase resource limits with explicit available budgets.
The command runs native `checkMesh -latestTime -allTopology -allGeometry`
on the static case, requires its successful audit and the matching passed
mass audit, and checks VTK cell and point counts against the native log.
It writes `fluid-mesh.vtu`, `checkMesh.log` and `mesh-audit.json` in a new
directory. Use the reviewed receipt's `mesh_sha256` and
`native_log_sha256` in the reconstruction specification and supply the
complete `fluid-mesh-evidence` directory via `--imaging-fluid-mesh`.
Replay verifies the export audit, native log and mass-audit identities,
checkMesh log digest and counts, and VTU digest and readback counts.
A directly supplied VTU remains supported for independently reviewed meshes;
the reconstruction receipt records whether an export audit was verified. Source topology digests and converted
coordinate type are retained. Count parity does not certify coordinate
rounding or the reconstruction geometry gate; actual native mesh conversion
and wall admission still require qualification. The reconstruction spec
supplies these keys:

- `native_log_sha256`, `mesh_sha256`, `max_mesh_file_bytes`.
- `geometry`: `clearance_m`, `max_cells`, `max_points`,
  `max_boundary_faces`, `max_queries`.
- `bandwidth`: either `fixed_half_width_m` (three positive half-widths in
  metres), or `neighbors`, `min_width_m`, `max_width_m`.
- `method`: `direct`, `posthoc`, or `auto`; `max_level`,
  `relative_volume_l1`, `max_parcels`, `max_contributions`, `max_leaves`,
  `max_population_entries`.

Auto measures both feasible algorithms once, choosing fastest under the same
estimated solid-volume L1 and output/transfer constraints. The contribution
budget applies per candidate; the geometry query budget is shared. No
automatic geometry relaxation, temperature substitution or physical accuracy
claim follows. An independently audited mesh and actual optical convergence
are required. Output leaf/entry/transfer limits are not peak process RAM or
device VRAM certificates. A conservative transfer cap counts every distinct
diameter as potentially scattering, so may reject a field a tighter measured
optical budget would admit.

The archive is named by the exact snapshot digest and stored create-only.
Use its receipt's `field_sha256` to pin independent device and tracking runs.
The viewer uses the same grid and audited frame identity; supply the matching
resolved grid configuration and an archive for each displayed frame. Camera
and display evidence must agree on the hierarchy digest. Both replay and viewer also verify
population conservation against the audited native parcels and match the
native log identity. For a temperature-resolved archive, record the native
parcel temperatures with `--require-temperature`. Existing
`cloud_band_integration` preserves the same field identity across wavelengths;
for progressive runs, integrate the confirmation subdirectory separately
from the pilot. Physical density remains distinct from display opacity.

The majorant spec contains exactly `resolution` (XYZ aligned power-of-two
subdivisions), `max_bytes` (host envelope), and `max_overlaps` (construction
work). Ordinary tracking must remain global. Native arbitrary-world-coordinate
and device qualification is still required.

The progressive spec supplies `rejection_halfwidth_pp`,
`radiance_relative_halfwidth_percent`, `min_batches`, `max_batches`, `seed`,
`max_primary_samples` and `max_raw_array_bytes`. Total budgets cover pilot
and confirmation, including conservative integrated-band array accounting.
The existing planner selects a fresh fixed confirmation size based on pilot
variance; it never pools pilot samples or repeatedly checks nominal intervals.
The terminal receipt is `progressive-result.json`. An unresolved precision
target is an explicit failed qualification, not a successful convergence
claim. The intervals are approximate pointwise 95% intervals, not sequential
or simultaneous image-wide confidence guarantees. For complete spectral
acquisition include every response node.

Use `benchmarks.compare_native_renderers` with one matched pair:
`--cpu/--cuda`, `--dense/--sparse`, `--exact/--adaptive`, or
`--global-majorant/--local-majorant`. Supply the same independent acquisition
configuration and predeclared absolute/relative margins. Each comparison
varies exactly one axis; adaptive reconstruction is an approximation screen,
not a claim of identical physical density. Actual device, viewer, fresh
plume and performance gates remain required before promotion.
