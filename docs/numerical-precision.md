# Adaptive and validated arithmetic

Status: proposed engineering design; source-reconciled against 2ba987be42f4c26ec894a41f2dbce3b9c43ee9a9.
No general constructive-real implementation is currently installed.

## Decision

Expand demand-driven precision selectively. Constructive real arithmetic
(CRA) represents an exact computable real by an evaluator that supplies
approximations at requested error bounds. It is not merely larger fixed
floating point precision, exact rational arithmetic, or adaptive Monte Carlo.
For numerical physics, rigorous real/complex ball arithmetic (FLINT Arb/Acb)
with precision escalation is often a more practical implementation of the
same demand-driven principle. For discrete geometric decisions, use an
adaptive exact predicate with a certified fast path. Use existing upstream
libraries, not a homegrown general arithmetic engine.

| Scope | Current implementation | Proposed precision layer |
|---|---|---|
| Particle mass, slip correction, relaxation, diffusivity, Brownian and settling encounter kernels | particles.py binary64, including pi and exp | Certified ball evaluation on the exact same formulas, with separately declared input uncertainty; compare near neutral buoyancy and equal settling speeds; reference checks first |
| Coagulation and pivot remapping | population.py Fraction, exact finite-grid Euler reference | Retain exact rational conservation and positivity oracle; allow certified real kernel values in a separate validation experiment, preserving symmetry and moment accounting |
| Particle-cell assignment and collision/contact predicates | coupling.py floor-based bins; upstream OpenFOAM transport | Certified comparison of coordinate-to-boundary expressions when a proven float error bound overlaps zero; deterministic half-open convention for exact boundary; robust upstream predicates for intersections |
| Mass inventory, optical sums and loading | math.fsum; binary64 residual and tolerance gates | Evaluate cancellation-sensitive residuals and gates with exact represented inputs or outward-rounded intervals; distinguish solver residual from arithmetic uncertainty |
| Mie/phase/thermal optics | miepython, binary64, adaptive angular table refinement, stable expm1 | Independent Arb/Acb special-function references for ill-conditioned cases and absorption differences, Planck-law references; bound series truncation as well as rounding; keep native solver ownership |
| Native CFD, DDA and polarized ray transport | OpenFOAM, ADDA, Mitsuba/Eradiate | Preserve native GPU/CPU arithmetic, validate with precision/convergence studies and selected certified reference cases; no per-ray arbitrary precision without measured justification |
| Statistical precision | paired seed Student-t/delta-method planning | Separate sampling uncertainty from arithmetic error; increasing bits cannot resolve statistical or physical uncertainty |

## Execution contract

1. Specify the physical quantity, units, input representation and uncertainty,
   required absolute/relative error, and resource budget before choosing precision.
   For exact binary inputs use their exact dyadic representation; for exact
   decimal source tokens preserve their decimal meaning. Do not recover
   nonexistent measurement accuracy by converting an already rounded float.
2. Evaluate with the native fast path where its error bound is established.
   For a threshold, accept the decision only when the enclosure proves it.
   Otherwise recompute the underlying expression at increased precision using
   a reviewed upstream library. A comparison at exact equality may be
   undecidable for general computable reals; use exact algebraic witnesses
   where available, or return explicit indeterminate/budget-exhausted status.
3. Keep rounding, discretization, model/input uncertainty and Monte Carlo
   uncertainty distinct in reports. A rigorous enclosure certifies only the
   mathematical expression and inputs actually enclosed; it is not a proof
   of physical accuracy or of an unbounded native solver.
4. Stage implementation: first particle-kernel and mass-audit reference
   enclosures; then near-boundary particle classification and sensitive
   optical/thermal references. Evaluate dependency footprint, reproducibility,
   actual runtime, memory, escalation frequency and oracle agreement before
   production admission. No blanket replacement of FP64, exact Fraction,
   or native GPU kernels. No new dependency authorized by this note alone.
5. Acceptance: adversarial cancellation, exact boundary, underflow/overflow,
   equal velocities, positive mass conservation, zero denominators and
   exhausted precision budgets; compare against independently derived
   analytic/rational cases. Record precision, enclosure, source values,
   achieved error and cost. Keep test oracles separate from production.

## Sources

- Hans-J. Boehm, *Small-data computing: Correct calculator arithmetic*:
  https://research.google/pubs/small-data-computing-correct-calculator-arithmetic/
- Hans-J. Boehm, *Towards an API for the Real Numbers*:
  https://research.google/pubs/towards-an-api-for-the-real-numbers/
- FLINT, *Ball arithmetic*: https://flintlib.org/doc/guide/types/ball-arithmetic.html
- FLINT, *Evaluating special functions*: https://flintlib.org/doc/algorithms/special-functions/overview.html
- Jonathan R. Shewchuk, *Adaptive Precision Floating-Point Arithmetic and
  Fast Robust Geometric Predicates* (1997): https://www.cs.cmu.edu/~quake/robust.html

Reusable AIRA knowledge candidates (proposed, not promoted): constructive
real arithmetic; rigorous ball arithmetic; adaptive exact geometric
predicates; separation of numerical and physical uncertainty. Search the
canonical Tome and Particle Queue before creating any knowledge particle.
This repository document owns the DustPhysics-specific implementation plan.


## First implementation increment (2026-12-08)

Stable buoyancy formula avoids cancellation of the rounded density ratio.
Particle grid classification uses an outward-rounded binary64 enclosure
and exact rational floor only when the fast result is ambiguous. The grid
is defined by its represented origin and spacing and half-open intervals,
not by independently rounded boundary products. Mass-history decisions
compare exact represented cumulative counter expressions with the exact
represented tolerance. Rounded report fields remain for existing consumers.
These changes use Python's existing Fraction and math functions, not a new
solver or dependency. Regression tests target neighboring floats, adjacent
density values and a counter difference that binary64 rounds away.
Benchmark the adaptive predicate on real parcel inventories before claiming
a performance improvement. Native rendering and transport are unchanged.


## Reuse and numerical ownership

The existing independent `reference/rational_collision_enclosure.py`
already encloses the nominal collision example using exact fractions,
series remainder bounds and Machin's identity. Retain it as an independent
oracle; do not add another custom interval library or duplicate production
particle solver. Evaluate FLINT/Arb against that witness before considering
a new locked dependency. Particle binning and stationary-axis optical
sightline classification now share UniformGrid.axis_index; native VTK
continues to compute segment lengths using represented voxel bounds.
The exact predicate is not a certificate of the full VTK intersection.
IrrimPhysics consumes DustPhysics optics through its existing vendor
submodule/artifact contract; no duplicate numerical package or SOCRATES build.


## Shared optical aggregation

Bulk, sparse phase, and mass-specific aerosol coefficients now use one
number-weighted cross-section reduction in scattering.py. Each sphere's
geometric area conversion has one owner; normalization by physical volume
or particle mass is applied by the caller. Retain phase weighting and
native solver policies at their respective physical layers. This changes
binary64 rounding order, not the physical closure. Tests compare the
same particle population across the bulk, spatial and phase paths.


The native-volume and direct-sightline paths now share the same passive
coefficient validation. Explicit atmospheric size populations and parcel
mixtures use the same phase-weight calculation without manufacturing
dummy particle positions. Native algorithms, error budgets and public
optics data contracts remain unchanged.


## Planetary Mie reuse

A native spherical scene shares one existing MiePreparation cache between
mass-specific closure validation and phase-component construction. Its
capacity is the already enforced maximum population size, with phase-text
caching disabled because this path does not use it. No second cache or
solver is introduced. The complete-spectrum preflight remains deliberately
independent, so invalid spectra fail before native rendering and memory
does not scale with the product of wavelengths and population bins.
A native integration test checks the actual upstream invocation count.


## Arb admission experiment

Python-FLINT 0.9.0 (released 2026-07-03) publishes compatible wheels for
CPython 3.10–3.14. The interactive execution environment returned no
available distributions even though its Linux x86-64 CPython 3.13 runtime
is supported. This is a package-access/resolution blocker, not evidence
that the release is incompatible; the exact infrastructure cause remains
unverified. Use the hash-locked CPython 3.14 wheel for a bounded, isolated
repository admission check. See https://pypi.org/project/python-flint/0.9.0/
and https://python-flint.readthedocs.io/en/stable/arb.html.

Run `python -m pip install --require-hashes --only-binary=:all: -r locks/arb-experiment-3.14.txt`
in the explicit experimental environment, then `python -m benchmarks.arb_collision_reference`.
The `Arb reference admission` workflow audits the candidate, runs upstream
tests, and compares all three collision observables with the existing
exact-rational witness using its exact nominal inputs. Fixed experiment
target: at least 80 relative accuracy bits, maximum 256 working bits.
Stop on disagreement or exhausted precision. Timings and achieved
accuracy are emitted, without claiming a matched-accuracy speedup.
The original independent witness and production dependency set remain
unchanged. No upstream patch or production dependency admission until
the experiment passes and further application-specific tests justify it.


## Certified particle API

Arb 0.9.0 passed its upstream suite and the independent rational
collision witness ([admission run](https://github.com/ophilar/DustPhysics/actions/runs/48024256319)).
The explicitly selected `dustphysics.certified_particles.collision_enclosure`
API now evaluates the same scalar particle formulas as the binary64
screening functions, with a caller-provided starting precision, accuracy
and maximum precision. It returns Arb enclosures, never a silently
rounded substitute. Exact zero settling cases are handled analytically.
The benchmark calls this API instead of carrying another formula copy.
The pre-existing hash-locked Arb profile is required only for this
serial precision workflow; renderer and CFD dependencies are unchanged.
Python-FLINT's context is global, so use a dedicated serial process.
No physical uncertainty or native trajectory error is certified.

Example after installing the reviewed Arb wheel:

```python
from dustphysics.particles import Gas, Sphere
from dustphysics.certified_particles import collision_enclosure
gas = Gas(300, 1.85e-5, 1.2, 66e-9)
bits, brownian, settling = collision_enclosure(
    Sphere(2.5e-6, 2690), Sphere(10e-6, 2690), gas, 9.81,
    initial_bits=32, target_bits=80, max_bits=256)
```

These are example accuracy budgets, not universal scientific defaults.
The dedicated workflow checks exact nominal values, near-cancellation,
symmetry, zero cases and explicit exhaustion.


## Thermal precision

The previous certified collision API passed its dedicated tests, security
audit and numerical references at 90553b4. Thermal contrast now uses the
analytical ratio (1-exp(-delta))/(1-exp(-x_cold)), with delta computed
from the temperature gap rather than subtracting two nearly identical
Planck exponents or two radiances. Both the native binary64 path and
explicit Arb reference share that stable ratio. The certified API uses
the exact SI defining constants and the same bounded precision controller
as the collision API. Native transport and Monte Carlo uncertainty are
unchanged. The Arb test workflow installs the existing locked base
profile to exercise the real thermal module. Regressions compare adjacent
temperature floats across visible, infrared and long-wave examples
against high-precision independent evaluations.


## Shared precision ownership

Fluxcommon now owns the precision controller and exact input conversion.
DustPhysics imports `fluxcommon_certified_arithmetic`; its previous local
controller is removed. The private Fluxcommon scientific integration workflow pins reviewed
consumer commits and verifies the shared code in the same process. For local operation use the same reviewed
revision in the existing shared Fluxcommon checkout, then install its
`packages/certified-arithmetic` into the explicitly selected scientific
environment following the package README. The existing Arb wheel lock
remains authoritative for this CPython 3.14 profile. No production
renderer dependencies, registry publishing or distribution license
changes are required.


### Internal integration boundary

Fluxcommon is a private repository. The public consumer's default
GitHub Actions token cannot read it. Certified arithmetic is an
explicit internal profile, verified by the owner-side Fluxcommon
scientific integration workflow. That workflow reads pinned public
consumer commits; no private repository credentials are exposed to
public CI. The ordinary public numerical and security checks remain
unchanged. The operator may run the certified integration tests from
an authorized existing Fluxcommon checkout.


## Constructive-real arithmetic comparison

Compare current binary64, FLINT Arb, FLINT Calcium (through the explicitly
experimental Python-FLINT 0.9 generic-ring binding), iRRAM, and the
Android constructive reals library (Google CR / Hans Boehm). The public
research workflow is independent of private Fluxcommon; no private
code or access credentials are required. Upstream source revisions and
the reviewed Arb wheel are pinned. Native build packages are obtained
from the signed Ubuntu distribution and their versions are recorded;
this is experimental build admission, not a production dependency lock.

The fixed corpus includes nominal particle collision ratio, near-equal
settling velocities, adjacent-temperature Planck contrast, near-parabolic
and irrational-radius orbital energy, and an exact algebraic zero.
All engines consume identical exact decimal/rational inputs from one
benchmark expression corpus. Native source is generated only as a thin
adapter to each upstream implementation; production physical formulas
remain in their respective projects. Fixed target: absolute error at most
2^-80 on each explicitly scaled observable; 512-bit Arb reference, with
the existing independent exact rational collision witness cross-check.
Report three cold process timings and peak RSS, including interpreter/JVM
startup and parsing. Binary64 is a control rather than an 80-bit candidate.
Record unknown, failure, timeout and failed accuracy as failed qualification,
not a numerical result; no candidate replaces a production path based on
this experiment alone.

The previous certified collision run 48025614812 achieved 121 relative
accuracy bits for the ratio at 128 working bits (median 31.677 microseconds
per in-process evaluation; not comparable with cold process timings).
The prior private owner-side integration run 48029006208 failed before
recording any step logs, so the infrastructure cause remains unverified.
This separate public comparison avoids that dependency while preserving
the private package. Do not duplicate the private implementation.

Upstream: https://github.com/norbert-mueller/iRRAM (a4d2409b9591227f1bbba93557989d0a2ba29d26),
https://android.googlesource.com/platform/external/crcalc/+/6db978c639e9bd5ac63fd88cbf3765d8c0fb3271,
https://python-flint.readthedocs.io/en/stable/, https://flintlib.org/doc/ca/index.html.


### First comparison and corrections

Run 48037157018: iRRAM and Arb qualified across the original six cases.
Median cold times: iRRAM 2.447 ms (6164 KiB peak RSS), Python Arb
66.109 ms (34260 KiB). Python binary64 64.960 ms (29104 KiB) did not
meet the 80-bit target. These are separate runner processes and include
startup and parsing; they do not establish an intrinsic arithmetic
throughput ratio. Google CR compilation failed because the old upstream
revision lacked StringFloatRep. The Python Calcium child failed, and
the pipeline accidentally masked its nonzero exit. Use direct FLINT
C Calcium APIs instead of the incomplete experimental Python bindings.
The revised workflow pins the later upstream Google revision and
enables shell pipefail. Child stderr is now retained on failure.
The irrational-radius case is corrected to use sqrt(51), rather than
sqrt(50) (both are irrational; the change makes the revised corpus
explicitly versioned). Re-run all candidates against the same corpus.


### Qualified cold results and repeated-workload comparison

Run 48038044643 qualified all four advanced arithmetic candidates on the
revised corpus. iRRAM: 2.572 ms / 6132 KiB; native Calcium: 2.738 ms /
8656 KiB; Google CR: 58.109 ms / 44400 KiB; Python Arb: 79.379 ms /
34276 KiB. Python binary64: 66.083 ms / 29212 KiB, below the 80-bit gate.
All six values passed for each advanced candidate. These measurements
include language startup on separate hosted runners.

The next comparison adds native Arb via the same generated FLINT C
expression tree as Calcium. Both native FLINT modes target the same
absolute output-radius budget, with a bounded 128/256/512-bit schedule.
Each candidate emits one corpus and then 100 fresh corpus evaluations
per process, three repetitions each. Validate every result; report the
worst absolute error, median amortized time and peak RSS. This reduces
startup bias but includes parsing, formatting and transport; it is
not an isolated arithmetic-kernel benchmark. No production backend
selection or new runtime dependencies are made in this experiment.


### Same-runner precision scaling

Run 48039606320 qualified all five advanced implementations in both
single-corpus and 100-corpus modes. The 100-corpus median amortized
times and conservative maximum absolute error bounds were:

| Backend | microseconds/corpus | peak KiB | maximum absolute error (rounded upward) |
|---|---:|---:|---:|
| native Arb | 55.581 | 5996 | 4.1e-37 |
| iRRAM | 283.202 | 6104 | 3.2e-29 |
| native Calcium | 356.854 | 8744 | 7.6e-44 |
| Google CR | 2519.417 | 143692 | 3.2e-29 |
| Python Arb | 4390.577 | 34808 | 4.1e-37 |
| binary64 control | 3428.571 | 29528 | 1 |

These are matched acceptance thresholds, not identical achieved
precision: the CRA adapters return a conservative dyadic enclosure
at 96 requested bits, while FLINT can overshoot the requested radius.
The direct C results use Ubuntu FLINT 3.0.1-3.1build1; Python-FLINT
0.9.0 is the separate reviewed wheel. These are empirical end-to-end
results, not intrinsic kernel throughput.

The next bounded iteration runs all candidates sequentially on the
same runner, at 80, 160 and 320 absolute target bits, with a 16-bit
output guard and 512-bit maximum FLINT working precision. A 1024-bit
referee checks all results at every target. Generate the same corpus
for each backend from its single expression source; compilation is
outside the timed process. Retain explicit failed qualification as
evidence and do not select a production backend until the comparison
is complete. Native FLINT Arb currently leads runtime, while iRRAM
is the faster genuine CRA candidate in the prior experiment.


### Decision: FLINT-first certified arithmetic

Same-runner qualification [48043242681](https://github.com/ophilar/DustPhysics/actions/runs/48043242681)
passed all five advanced implementations at every accuracy target.
Median amortized microseconds per six-expression corpus:

| Backend | 80 bits | 160 bits | 320 bits |
|---|---:|---:|---:|
| native Arb | 82.993 | 77.077 | 90.616 |
| iRRAM | 279.981 | 200.937 | 444.114 |
| native Calcium | 536.570 | 547.073 | 582.167 |
| Google CR | 3961.692 | 4283.753 | 5036.629 |
| Python Arb | 6259.516 | 4825.152 | 4819.157 |

Native Arb was fastest at every target. These are end-to-end timings
including fresh expression construction, parsing, serialization and startup
amortized across 100 corpora, not isolated operation timings. Python
evaluation repeatedly parses the AST and constructs rational constants;
this is not the cost of the existing production scalar APIs. Identical
acceptance thresholds do not imply identical achieved precision.
The binary64 direct-expression control missed the accuracy target, not
a claim about the stabilized production formulas or GPU throughput.

Retain FLINT Arb as the single certified numerical backend, with the
shared Fluxcommon precision controller and Python-FLINT binding for
existing scalar diagnostics. Prefer native FLINT when profiling an
actual hot native path establishes a benefit; do not create another
production wrapper or rewrite solvers on benchmark evidence alone.
Use exact rational/algebraic predicates when sufficient; reserve
Calcium for demonstrated symbolic exactness requirements and iRRAM for
demonstrated constructive-real requirements. Neither warrants an
additional production dependency for these six observables. Google CR
is an independent reference candidate, not a runtime dependency.
Keep native floating-point/GPU field computations and separate physical
model/convergence error budgets.

Owner-side shared-code integration [48029006208](https://github.com/ophilar/FluxCommon/actions/runs/48029006208)
passed on its second attempt: DustPhysics five certified integration
tests and the rational collision comparison; IrrimPhysics eight passed,
one skipped (native AMUSE unavailable). Both passed the shared package
tests and upstream FLINT tests. The integration receipts apply to the
pinned consumer revisions, not arbitrary future commits. No upstream
patch is justified by the comparison; next profile actual scalar
batches and evaluate native migration only when warranted.
