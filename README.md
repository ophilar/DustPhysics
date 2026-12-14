# DustPhysics

**How much can a polarization filter reduce light scattered by a vehicle's dust cloud?**

DustPhysics simulates airflow, airborne mineral particles and the light they scatter into a camera. It compares filtered and unfiltered visible and long-wave infrared (LWIR) radiation at diagnostic standoffs of 30 and 50 m.

## What it does

- **OpenFOAM:** vehicle wake, particle motion, deposition and mass conservation.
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

Use separate environments for the two Python versions and for stock Mitsuba versus Eradiate. For other platforms, review and regenerate platform-specific wheel hashes.

To replay an existing simulation, download a successful vehicle-wake artifact from [GitHub Actions](https://github.com/ophilar/DustPhysics/actions), then follow the optical replay commands in [foam-replay.yml](.github/workflows/foam-replay.yml). To regenerate the flow locally, follow the pinned OpenFOAM package installation and case command in [vehicle-wake.yml](.github/workflows/vehicle-wake.yml). See [engine ownership](docs/engine-ownership.md) for CUDA build and verification.

For a controlled exact-storage comparison, repeat the same `benchmarks.vehicle_sightlines` native imaging command with the same audited snapshot, material, profile, seeds, renderer variant and reviewed source-built wheel. Add `--imaging-sparse-transfer-bytes <positive-byte-budget>` only to the sparse run; choose new evidence output paths for both. Use a diagnostic profile with global tracking (no local extrema) in both runs. The sparse case uses the existing level-zero diameter counts, not smoothed or coarsened populations. The report identifies storage and records model preparation time, coefficient/index array bytes, phase-weight bytes (dense field storage versus sparse transfer rows), optical transfer bytes, and existing scene-build/render timings. These byte counts are not peak RSS or VRAM. Compare the same Stokes observables and independent replicates before drawing performance conclusions. Native temperature sources retain the same cell assignment and exact LTE source. Actual CUDA and archived-plume comparisons remain experimental.

For certified particle collision calculations, use the separately hash-locked Arb profile and the [numerical precision operator example](docs/numerical-precision.md#certified-particle-api).

## Visualizations

| Output | Where to view it |
| --- | --- |
| 3D airflow and vehicle wake | OpenFOAM case in ParaView |
| Dust particle clouds over time, diameter and velocity | `VTK/lagrangian/` in ParaView |
| Visible/LWIR intensity and Stokes I, Q, U, V | `stokes.npz` image arrays |
| Linear polarization degree and angle, circular components | `stokes.npz` maps |
| Ideal linear filter images at 0°, 45°, 90°, 135°, cloud contrast and filter-specific changes | `stokes.npz` maps |
| Optical depth, direct transmission, mass balance and filter rejection | JSON reports, suitable for plotting |

For a complete cloud replay, generate an offline interactive HTML viewer and open it in your browser:

```bash
python -m benchmarks.view_cloud --evidence vehicle-imaging-evidence --output viewer.html --max-archive-bytes 268435456
```

Each condition expands into full-Stokes and filter images with common intensity scales and rejection tables. The optical replay workflow also creates this viewer. For individual image arrays, use NumPy and Matplotlib:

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

Use `source` for the pinned source build. The native vehicle workflow has a
`thermal_only` option. The fixture audits actual exported temperature and
emissivity, not prescribed temperatures from the existing wake. Full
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
python -m benchmarks.record_plume --artifact vehicle-wake-evidence-dust \
  --mass-audit vehicle-wake-evidence-dust/mass-audit.json \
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
same audited broad 24/64-size-class wake and material inputs used by
`vehicle_sightlines`:

```bash
python -m benchmarks.plume_mvp --artifact vehicle-wake-evidence-dust \
  --mass-audit vehicle-wake-evidence-dust/mass-audit.json \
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

> Set up https://github.com/ophilar/DustPhysics on this PC. Read README.md, docs/research-program.md, docs/engine-ownership.md and the relevant GitHub workflows. Inspect OS, CPU, RAM, GPU, drivers, disk space and existing installations first. Use one repository checkout on main, pinned native sources and hash-locked dependencies; keep required Python environments isolated. Prefer the GPU where its native physics has been verified; otherwise use the explicit CPU reference. Run numerical and native tests, replay the latest successful vehicle-wake artifact, and produce the existing scientific plots and ParaView views. Compile and test the CUDA variant if supported, preserving CPU/GPU equivalence and provenance. Never fabricate results, weaken tests, silently fall back or overwrite user data. Report exact commands, measured results, evidence paths and genuine blockers. Continue autonomously through safe reversible steps; ask before privileged installation or destructive changes.

## Research status

CPU numerical, native polarized imaging and vehicle-wake/replay tests have passed. CUDA is experimental; successful compilation and real-device equivalence are required before promotion. The prescribed dust source, illustrative geometry and independent-particle scattering are research assumptions; real-world calibration remains separate.

[Physical theory](docs/theory.md) · [Research program](docs/research-program.md) · [Adaptive arithmetic roadmap](docs/numerical-precision.md) · [Engine ownership and evidence](docs/engine-ownership.md) · [Reference checks](reference/README.md) · [Security review](docs/security-review.md) · [CI results](https://github.com/ophilar/DustPhysics/actions)
