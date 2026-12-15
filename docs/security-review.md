# Security review — 2026-12-07

Baseline: security run 47800280618 on d7ce3b353d4572d4dfd6bb8026c9caa317c8d386. All seven jobs passed; 127 unittest cases and one pytest case passed. Dependency checks reported no known vulnerabilities; Bandit reported zero medium/high issues and 25 low-severity findings. Secret scanning passed.

## Static finding disposition

- B607 (four partial executable paths): corrected the two Git calls in material_data and the two foamDictionary calls in vehicle_dust. Git resolves to an absolute trusted environment executable; foamDictionary resolves inside the selected OpenFOAM installation. Commands now have finite timeouts.
- B404/B603 (16 subprocess import/execution warnings): expected native solver and Git interfaces in dda_crosscheck, material_data, vector_aerosol, vector_mineral, vehicle_dust and scattering. Calls use argument vectors rather than a shell; resolved binaries and scientific inputs are explicit trusted operator/CI selections, not arbitrary remote commands. ADDA now rejects invalid timeout values. This is a local scientific execution trust boundary, not a sandbox for untrusted solvers or datasets.
- B101 (five pytest assertions): intentional test assertions in test_nofe_optical_pipeline.py. They are executed by pytest, not production input validation.

Keep reporting these findings; no broad rule suppressions. The new changes require fresh regression and native evidence.

## Remaining external boundaries

CESAM exact CAD remains gated by the publisher's HTTP 404. Native source build and mineral-pulse execution are now verified (see below); the package-based carrier-flow replay still requires fresh runtime evidence. Both historical topic branches have been merged; their deletion requires authenticated Git ref deletion. Linux wheel locks cover the tested platforms only. No claim of absolute software security is implied.

## Follow-up remediation

Security run 47807729608 passed all seven jobs; native ADDA integration passed. The memory-hardening commit passed 130 unittest cases, two pytest cases, native polarized volume admission, Mitsuba transport and OpenFOAM artifact optical replay. Audit-tool wheels are now locked using the two actual pip resolution artifacts (16053428223 and 16052863689). Both platform-specific audit environments are themselves vulnerability-audited. The new locks and the subsequent timeout-only change passed all seven security jobs in runs 47814525460 and 47814614655, including 130 unittest cases and two pytest cases. The four partial-path findings remain resolved; the newly added pytest assertions are intentional test-only warnings. The NOFE/phase bounds constrain retained values and input size, not total process RSS or device allocations.

## Integrated verification checkpoint

On 69b8d2652ca1d76a221ecd1dd7054f29ff1ffacf, security run [47814614655](https://github.com/ophilar/DustPhysics/actions/runs/47814614655) completed successfully. The native OpenFOAM source build, unchanged transport benchmark, and prescribed mineral pulse passed [47799042572](https://github.com/ophilar/DustPhysics/actions/runs/47799042572) after submodule identity hardening. Native mass-history artifact 16057019968 reports maximum global residual 5.000000000138018e-13 kg, maximum interval residual 1.000000000001134e-12 kg, with the declared 5e-12 kg absolute and 1e-5 relative log-counter tolerance. These are numerical conservation checks, not independent experimental validation. Optical analysis of that pulse was triggered in [47815022827](https://github.com/ophilar/DustPhysics/actions/runs/47815022827); vehicle package download/replay is separately running in [47814614651](https://github.com/ophilar/DustPhysics/actions/runs/47814614651). No new software changes are needed merely to await these runs. CESAM CAD retrieval and deletion of fully merged branches remain externally blocked.

## Optical replay acceptance

The mineral-pulse optical replay [47815022827](https://github.com/ophilar/DustPhysics/actions/runs/47815022827) passed; inspected artifact 16057309094 (pulse-optics.json). It contains four snapshots (0.01, 0.02, 0.05, 0.1 s), 17/27/42/58 occupied cells on the 108-cell grid, all seven visible/LWIR wavelengths, and native volume-query verification. VTK-derived suspended masses agree with the reported native masses at all four times. Source revisions and source hashes are preserved. The nominal Niger shortwave indices used in this run match the published Table 4 values (n=1.51, spectral sigma_n=0.04; k at 470/520/660 nm = 0.0061/0.0048/0.0031). The 2023 corrigendum (https://doi.org/10.5194/acp-19-15503-2019-corrigendum) concerns Table 6, not Table 4. Publisher PDF image retrieval was unavailable, and the independent machine-readable publisher table/uncertainty reconciliation remains pending; retain the provisional data status. No experimental scene validation follows from the numerical replay.

## Publisher material reconciliation

The shortwave acquisition and comparison job [47817226617](https://github.com/ophilar/DustPhysics/actions/runs/47817226617) passed. Artifact 16058328337 confirms all 19 sample names, seven wavelengths and 304 nominal/uncertainty values (including 133 spectral sigma_k values) matched the hash-reviewed publisher workbook. These are reported marginal uncertainties, not an inferred covariance model. Static security analysis of the initial XML reader flagged B314; the correction reuses the already audited defusedxml wheel, forbids DTDs and tests the unsafe-input rejection. Fresh security and material-source verification is required for the corrected reader.

## Follow-up audit fixes

The independently reconciled shortwave dataset now supplies the publisher workbook hash and selected per-wavelength sigma_k in optical replay provenance. Nominal physics is unchanged. NOFE input/retained-value/volume and phase parcel/table/volume limits are explicit caller controls; defaults retain the earlier safety policy. These are not GPU memory admission guarantees. The longwave reader enforces a compressed archive bound, and VTK provenance hashes stream instead of duplicating whole inputs in RAM. The carrier interval check no longer relies on Python assert. The exact elan release bootstrap now requires the official GitHub release asset digest before extraction or execution; the publisher digest is now committed in locks/elan-linux-amd64.txt from successful Lean run 47821898451.

GPU boundary: Eradiate's current upstream radiometric kernel explicitly supports scalar double-precision variants only and does not use CUDA (https://eradiate.readthedocs.io/en/latest/developer_guide/dev_install.html). Stock Mitsuba CUDA variants do not establish compatibility with Eradiate's eoheterogeneous/eovolpath plugins or numerical contracts. Preserve the verified CPU path until a native GPU implementation passes identical physical and convergence tests. No silent backend substitution. Validation on the target GPU remains required.

## Verification of follow-up corrections

Run [47822145343](https://github.com/ophilar/DustPhysics/actions/runs/47822145343) passed all seven security jobs, all nine dependency lock checks, 133 unittest and two pytest cases. Numerical references [47822145507](https://github.com/ophilar/DustPhysics/actions/runs/47822145507) passed. Lean verification [47821898451](https://github.com/ophilar/DustPhysics/actions/runs/47821898451) passed with elan 4.5.0 and publisher digest 797beeb1244d07a6887942f85b32b5c03339c5a69adbb24ffa6ca747eb6bd5e4, captured from the successful download and version check. All seven archived vehicle-optics replay shards and the reference replay passed [47821753279](https://github.com/ophilar/DustPhysics/actions/runs/47821753279). Fresh carrier-flow execution remains pending; archived replay success does not substitute for fresh CFD verification. The older 40-minute package attempt failed after 116280192 bytes; the corrected downloader retains partial bytes across bounded attempts and verifies the complete digest before installation.

## 2026-12-08 targeted audit remediation

Centralize vehicle experiment selection in the existing replay configuration and executable plan; preserve the current four matrix variants. Spectral discovery distinguishes complete bands from declared monochromatic diagnostics, including time/run suffixes. Spectral integration checks shared renderer, units, radiation component, material/snapshot provenance, complete planned conditions and raw seed inventory. It bounds archive and frame reads and uses the existing disk spool for integrated images. Planetary experimental CUDA requires the same reviewed-wheel check as vehicle replay. Reuse one native VTK inventory read per audited snapshot and one cell assignment per distinct snapshot/grid; preserve the nearest-cell estimator and physical coefficients. Stream provenance hashes and apply existing-size input budgets (VTK 512 MiB and one million parcels, JSON 1/16/64 MiB according to input type, spectral archive 256 MiB). These are explicit engineering resource boundaries, not native-device memory guarantees. Regression coverage added; fresh automated and native evidence pending. The ongoing 32x plume is not restarted or cancelled by this correction.

## Follow-up audit remediation

The previous broadband regression was reproduced in all four integration
jobs of run 47999876801: old spectral artifacts lacked wavelength_nm.
Regenerate the four full bands on the reviewed native replay pipeline
instead of weakening the metadata contract. Preserve the twelve convergence
diagnostics on push; manual integration accepts an explicit completed run.
Reuse a streaming ZIP inventory and a shared NPY header/payload validator
before allocating Stokes frames. Apply the same file validation and SHA-256
implementation to the relevant acquisition paths. Native VTK input is
explicitly limited to bounded OpenFOAM ASCII parcel exports; preflight
declarations before calling VTK, retaining native interpretation of the
physical fields. Reject underflow and lost mixture complements in native
float32 conversion. Planetary aggregate budgets are explicit operational
limits (2 billion primary samples and 64 GiB raw Stokes by default).
Fresh verification is required; no physical convergence claim.
