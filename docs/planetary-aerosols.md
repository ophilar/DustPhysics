# Planetary aerosol interface

DustPhysics owns particulate optical properties and microphysics. IrrimPhysics owns planetary state, aerosol abundance/source history and AGNI/ExoPlaSim climate orchestration. SOCRATES remains the authoritative band-averaging/radiation solver. No duplicate atmospheric solver.

`python -m dustphysics.aerosol --material <reviewed-nk.yml> --density <kg/m3> --population <bins.json> --wavelengths <wavelengths.json> --output optics.json`

Population JSON contains a list of objects with `diameter_m` and `number_weight`; wavelengths are increasing SI metres. Material is a supported tabulated nk record. The export is versioned `dustphysics.aerosol-optics.v1`, containing mass absorption/scattering in m²/kg particle mass, scattering-weighted asymmetry, explicit number distribution, source fingerprint and solver version. Host refractive index is unity; independent homogeneous spheres only. Inputs must be justified for the actual temperature, pressure and composition. The export does not imply climate integration or validity beyond those assumptions. No wavelength extrapolation. Outputs are exclusive-create.

SOCRATES may be reused from an explicitly selected existing native installation; do not clone or build a duplicate native engine merely for DustPhysics. Climate adapters must prove spectral coverage, density and native input semantics before enabling aerosols. AGNI's native Mie and SOCRATES paths provide independent references; ExoPlaSim's single-radius aerosol transport requires a monodisperse population and its own native spectral format.

Native band averaging command: `python -m dustphysics.socrates --optics optics.json --spectrum <selected-spectrum> --executable <scatter_average_90> --output native-bands --weighting uniform --timeout-seconds 120`. Other weighting modes are solar (explicit solar file), Planck and differential Planck (explicit temperature). The adapter uses a private run directory, no shell wrapper, refuses uncovered bands and records native executable/spectrum fingerprints. Uniform weighting is a diagnostic, not a climate prescription. See IrrimPhysics `docs/aerosol-coupling.md` for the downstream column command.

## Qualification

Native SOCRATES compilation and band averaging passed on 900e96a302f1264b7f09750204cfcd1969505027 ([run 47878339240](https://github.com/ophilar/DustPhysics/actions/runs/47878339240)). The independent native workflow additionally exercises the pinned IrrimPhysics consumer using the actual generated band file. This is a test of the exchange path, not planetary radiative equilibrium or aerosol abundance. The native build is scratch-only; local consumers share the explicitly selected installation.
