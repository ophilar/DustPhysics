# DustPhysics

Physics-first research into dynamic particulate media and electromagnetic propagation across wavelengths. Particle transport, scattering and radiative transport precede sensor-specific measurement models.

## Initial milestone: formal verification

Six draft scalar identities concern positive conservative remapping, quadratic moment bias and coalescence. They do not establish continuum convergence, electromagnetic model validity or physical calibration. Their kernel verification is pending until the verification runner succeeds.

Install [elan](https://github.com/leanprover/elan) using its official instructions, with Git, Bash and Python 3 available. Then run:

```bash
./verify.sh
```

Lean and Mathlib are pinned to v4.36.0. Retain the resolved lake-manifest.json and evidence/ output for reproducible replay. The runner records input hashes, toolchain versions, Mathlib commit, compiler output and transitive axiom reports. A missing report, compilation failure or axiom outside the standard allowlist fails verification.

Next: verify finite-grid invariants and residual estimates, then foundational functional-analytic assumptions. Physical simulation and sensor models follow only after the corresponding theory and numerical formulation are established.
