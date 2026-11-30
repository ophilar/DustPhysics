# DustPhysics

Physics-first research into dynamic particulate media and electromagnetic propagation across wavelengths. Particle transport, scattering and radiative transport precede sensor-specific measurement models.

## Research reference code

Twelve retained executable checks cover many-particle scattering, reduction bounds, polarization, stochastic transport, Rayleigh scaling, coupled dynamics, population balance, collision kernels, conservative discretization and exact nominal collision enclosures. See [reference](reference/README.md).

```bash
python -m pip install --upgrade sympy
python replay_reference.py
```

## Reusable physical kernels

- `dustphysics.particles`: spherical-particle mass, slip-corrected Stokes relaxation, Brownian diffusion, buoyancy-corrected settling and separate limiting encounter kernels (SI, binary64 screening).
- `dustphysics.population`: exact-rational conservative mass remapping and closed-grid binary coagulation step with explicit positivity and domain checks.

These are restricted reference models. Their numerical and physical validity is separate from the historical witness checks. They do not constitute a validated continuum or electromagnetic simulator.

```bash
python -m unittest discover -s tests
```

## Formal verification

Install [elan](https://github.com/leanprover/elan) using its official instructions, with Git, curl, Bash and Python 3 available. Run:

```bash
./verify.sh
```

The runner always resolves current upstream Mathlib and its required Lean toolchain; these must be compatible. No fixed release is mandated. It records resolved commits, toolchain, manifest, source hashes, compiler output and axiom reports in evidence/ for replay. Six scalar identities are draft until the kernel and transitive axiom checks succeed. Historical reference checks are not general mathematical or physical validation.

Next: finite-grid invariants and residual estimates, foundational assumptions, then numerical formulation and physical validation before sensor models.
