# Shared high-fidelity scene renderer

DustPhysics owns the rendering adapter for all physical worlds, including
IrrimPhysics. It reuses the existing hash-locked Eradiate-Mitsuba 0.6.0
kernel (native full-Stokes eovolpath, native sphericalcoordsvolume, native
Mueller blendphase). There is no second radiative transfer implementation.
Cartesian dust scenes and spherical planetary scenes share native scene
composition, path tracing, Stokes extraction and evidence storage.

Run in the existing locked **Eradiate Python 3.12** environment (not the
3.14 aerosol-export environment):

```bash
python -m dustphysics.planetary_scene --scene scene.json --optics optics.json --output new-run --variant scalar_mono_polarized --seed 42
```

Select cuda_mono_polarized only if the existing native CUDA kernel is
built and verified; pass --imaging-wheel and --imaging-wheel-sha256.
The same wheel admission gate as vehicle rendering is mandatory. No silent fallback. The scene contract v1 includes:
- radius_m, outer_radius_m, particle_density_kg_m3 on equally spaced radial
  cells (inner to outer); explicit provenance and fixed particle material
  and size distribution in the separate optics.json.
- spectral: increasing exact optics.json wavelengths; each row provides
  wavelength_m, gas_absorption_m_inv and rayleigh_scattering_m_inv arrays
  on those cells, surface_reflectance and stellar_irradiance_w_m2_m.
  Zero denotes a physically prescribed absent component, not missing data.
- stellar_direction: unit direction of incident photons; camera: origin_m,
  target_m, up, fov_deg (horizontal), width, height, spp.
- angular: initial_intervals, max_intervals, tolerance for native Mie
  Mueller table refinement. The phase is weighted by local scattering
  coefficients, not number fractions.

Outputs are raw wavelength-resolved Stokes radiance in stokes.npz with
input hashes and native variant in report.json. No artistic color grading
or implicit spectral response. The cinematic conversion below uses the native CIE observer. Native tests use synthetic
sphere/radial fields; these are integration witnesses, not world calibration.
Scope: radial atmosphere, Lambertian sphere, collimated stellar illumination,
independent scatterers; no terrain, thermal emission or cloud geometry yet.

## Cinematic color output

Render a complete 360–830 nm grid with at most 5 nm spacing. Then run `python -m dustphysics.cinematic_color --run <native-run> --output <new-color-directory> --exposure <positive-display-scale> --max-frame-bytes <budget> --max-gap-nm 5` in the same locked renderer environment. The native Mitsuba CIE observer and XYZ transform are reused; exact piecewise-linear spectral integration yields physical XYZ (Y in cd/m²), signed linear RGB NumPy and HDR EXR, plus an explicitly exposed sRGB PNG. To use an explicit reference-white luminance in cd/m², set exposure to its reciprocal. Display clipping is measured; HDR and raw Stokes remain intact. Spectral and Monte Carlo convergence still require explicit refinement studies.

Orbital cameras explicitly derive a clipping interval in metres from the planet and atmospheric extent; the native 10 km far-plane default is unsuitable for planetary scenes. Observer regression uses independent trapezoidal integration of native CIE samples rather than the approximate upstream normalization constant.

Planetary renders enforce aggregate primary-ray and raw Stokes budgets,
defaulting to 2 billion samples and 64 GiB of raw spectral arrays. Set
--max-samples and --max-stokes-bytes explicitly for a larger deliberate
experiment. These bound work estimates and raw evidence, not all native
renderer allocations or stochastic path lengths.
