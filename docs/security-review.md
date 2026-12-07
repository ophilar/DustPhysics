# Security review — 2026-12-07

Baseline: security run 47800280618 on d7ce3b353d4572d4dfd6bb8026c9caa317c8d386. All seven jobs passed; 127 unittest cases and one pytest case passed. Dependency checks reported no known vulnerabilities; Bandit reported zero medium/high issues and 25 low-severity findings. Secret scanning passed.

## Static finding disposition

- B607 (four partial executable paths): corrected the two Git calls in material_data and the two foamDictionary calls in vehicle_dust. Git resolves to an absolute trusted environment executable; foamDictionary resolves inside the selected OpenFOAM installation. Commands now have finite timeouts.
- B404/B603 (16 subprocess import/execution warnings): expected native solver and Git interfaces in dda_crosscheck, material_data, vector_aerosol, vector_mineral, vehicle_dust and scattering. Calls use argument vectors rather than a shell; resolved binaries and scientific inputs are explicit trusted operator/CI selections, not arbitrary remote commands. ADDA now rejects invalid timeout values. This is a local scientific execution trust boundary, not a sandbox for untrusted solvers or datasets.
- B101 (five pytest assertions): intentional test assertions in test_nofe_optical_pipeline.py. They are executed by pytest, not production input validation.

Keep reporting these findings; no broad rule suppressions. The new changes require fresh regression and native evidence.

## Remaining external boundaries

CESAM exact CAD remains gated by the publisher's HTTP 404. Native OpenFOAM package/source builds and vehicle wake replay require successful runtime evidence. Both historical topic branches have been merged; their deletion requires authenticated Git ref deletion. Linux wheel locks cover the tested platforms only. No claim of absolute software security is implied.

## Follow-up remediation

Security run 47807729608 passed all seven jobs; native ADDA integration passed. The memory-hardening commit passed 130 unittest cases, two pytest cases, native polarized volume admission, Mitsuba transport and OpenFOAM artifact optical replay. Audit-tool wheels are now locked using the two actual pip resolution artifacts (16053428223 and 16052863689). Both platform-specific audit environments are themselves vulnerability-audited. These new locks require fresh verification. The NOFE/phase bounds constrain retained values and input size, not total process RSS or device allocations.
