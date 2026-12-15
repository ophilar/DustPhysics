# Physical theory and model contracts

This is the maintained mathematical specification for DustPhysics. It covers terrestrial dust, optical/polarimetric acquisition and the particulate interface to planetary scenes. It states equations, assumptions, units and limits; it does not certify any particular simulation. The [research program](research-program.md) owns experimental priorities and changing evidence; [engine ownership](engine-ownership.md) owns native solver selection; [numerical precision](numerical-precision.md) owns arithmetic and error-control policy. Read these together. Physics qualification precedes derived products.

## Design authority and scientific development order

The theory is normative: physical correctness is established independently of the existing implementation. The dependency direction is **scientific theory → physical model → numerical algorithm → implementation → verification → physical validation**. Existing code, tests and native engine limitations are evidence of implementation status, not authorities for physical laws.

For each capability:
1. Establish the governing laws, derivations, units and conventions from reliable scientific references and independent mathematical checks.
2. Specify the model's initial/boundary conditions, constitutive closures, approximations, validity domain, conserved quantities and unresolved assumptions.
3. Design numerical realization and engine interfaces that implement that model, with explicit accuracy and resource criteria.
4. Trace each equation and assumption to its implementation and independent acceptance tests. Verify mathematical consistency, limiting cases, conservation and convergence; validate physical predictions separately against independent evidence.
5. Resolve discrepancies by correcting the implementation when the theory is sound. Amend the theory only for an independently justified scientific correction or explicit model extension; record the reasoning and affected tests. Engine constraints may limit admitted capabilities, but cannot redefine the required physics.

Maintain the complete theoretical specification even where implementation is partial. Preserve existing capabilities and record gaps in the research program rather than silently weakening models or acceptance criteria. A passing test suite is not sufficient evidence that the underlying model is correct.

## Coupled model architecture

One physical state drives all capabilities. Let the carrier state be (rho_g,u_g,T_g,composition), and each particle population carry position/velocity, number or multiplicity, size, shape, composition and temperature. The particle state and geometry are the shared inputs to electromagnetic and thermal closures. From the same population derive beta_abs, beta_sca, beta_ext, Mueller scattering and j_lambda. Do not independently fit these coefficients and emissivity for a single physical realization. The radiative field in turn supplies absorption/heating to the particle energy equation when thermal feedback is enabled. Sensor acquisition, transmission, polarization and exports are observations of this same state and transport solution, not independent physical models.

The carrier and particle energy equations must exchange equal and opposite convective heat in two-way coupling. For each species, integrate the spectral absorption-minus-emission term in §6 over particle number density; this is the opposite of the net particulate radiative source in §5. Scattering alone does not heat an elastic-scattering particle. If the gas is radiatively active, include its own absorption/emission consistently in both balances. One-way and frozen-state approximations remain admissible only with explicit assumptions and qualification. This architecture does not require one monolithic numerical solver.

## 1. Scope, conventions and state

Use SI: position x [m], physical time t [s], particle diameter d [m], material density rho_p [kg/m³], vacuum wavelength lambda [m], temperature T [K], propagation direction Omega (unit vector), solid angle [sr]. Spectral radiance I_lambda is W m^-3 sr^-1 (per metre wavelength), not W m^-2 sr^-1 µm^-1; multiply by 10^-6 for the latter. Stokes vector S=(I,Q,U,V)^T uses the same units for every component. I includes both orthogonal polarization states. Define the transverse reference basis, handedness, time convention and direction of propagation for all Mueller matrices. Rotate between local scattering planes and sensor bases before summation. Passive material optical constants are n and k>=0; conversion to the selected solver's complex-index/time convention happens at its adapter.

A physical realization comprises carrier flow and parcel state at a declared time, material/size/shape populations and temperature, surface geometry and optical boundary conditions, external sources and sensor state. The reference model assumes classical incoherent radiative transport, sparse independent scatterers, a nonabsorbing unit-index host for particle Mie calculations, scalar extinction for spherical or suitable randomly oriented populations, elastic scattering and local thermal equilibrium of each emitting population at its prescribed temperature. A particular simulation must justify its applicable subset. Polarized transport does not imply aligned-particle dichroism, coherent fields, heat-transfer prediction or calibrated carrier-flow generation.

## 2. Carrier dynamics and particulate matter

For a continuum carrier, mass and momentum balances are

    partial_t rho_g + div(rho_g u) = s_m
    partial_t(rho_g u) + div(rho_g u tensor u) =
        -grad p + div(tau_g) + rho_g g + s_u.

The stress closure, turbulence, compressibility, wall conditions and particle feedback belong to the selected OpenFOAM model, not to a duplicate DustPhysics CFD solver. For an incompressible constant-density carrier with no mass source, div(u)=0. A prescribed-source, frozen RANS plume is a conditional approximation; it does not resolve arbitrary transient entrainment or turbulent fluctuations. Source position, emitted mass/size flux, deposition, escape, boundary conditions and carrier convergence must be specified.

Particle trajectories obey dx_p/dt=v_p, m_p dv_p/dt=sum of physical forces (drag, gravity/buoyancy and other justified forces). For an isolated homogeneous sphere,

    V_p = pi d^3/6, m_p = rho_p V_p
    Re_p = rho_g d |u-v_p| / mu_g
    Kn_d = 2 ell/d
    C_c = 1 + Kn_d [1.257 + 0.4 exp(-1.1/Kn_d)]
    tau_p = rho_p d^2 C_c/(18 mu_g)
    D_p = k_B T_g C_c/(3 pi mu_g d)
    v_settle = (rho_p-rho_g) g d^2 C_c/(18 mu_g).

The last three are isolated low-Reynolds-number Stokes/slip expressions implemented in particles.py, not universal drag laws. Downward settling is signed; Brownian diffusivity uses gas temperature. Confirm continuum/slip and drag regimes before using them; native transport may use different physically justified drag laws.

For particles i,j, R=(d_i+d_j)/2, limiting encounter kernels [m³/s] are K_B=4 pi R(D_i+D_j), K_G=pi R²|v_i-v_j|. They assume diffusion-limited absorbing contact and geometric differential settling respectively; encounter is not necessarily sticking. The closed well-mixed binary-sticking number density n(m) per mass interval satisfies

    partial_t n(m) = (1/2) integral_0^m K(m',m-m') n(m') n(m-m') dm'
                    - n(m) integral_0^infinity K(m,m') n(m') dm'.

A symmetric kernel and conservative mass remapping preserve total mass integral m n(m) dm, while sticking reduces particle number. population.py is an exact-rational discrete witness, not a promoted vehicle-population solver. Fragmentation, resuspension and collision efficiency require justified closures.

A computational parcel with multiplicity N represents N physical particles. For cell volume V, n_i=N_i/V; particulate mass density rho_d=sum_i n_i m_i and solid volume fraction phi=sum_i n_i V_i. Mass accounting is initial plus injected = airborne plus deposited plus escaped plus remaining modeled inventories; quantify residual. Do not equate parcel count with physical particle count. Changing parcel sampling, size quadrature and voxel size are different refinement axes, and changing source mass to compensate for discretization obscures convergence.

## 3. Single-particle electromagnetic scattering

The upstream Maxwell solver imposes incident-field and outgoing-wave conditions with electromagnetic material properties and geometry. For a homogeneous sphere in a lossless unit-index host, the size parameter is x=pi d/lambda and the area A=pi d²/4. Mie efficiencies give

    C_ext = A Q_ext, C_sca = A Q_sca, C_abs = C_ext-C_sca >= 0
    C_ext = C_abs+C_sca.

Cross sections [m²] quantify extinguished, scattered and absorbed power per incident irradiance. Extinction includes redirection by scattering and genuine absorption. Mie uses the exact sphere geometry at a given x and index; ADDA/DDSCAT discretize arbitrary shapes into dipoles and require independent lattice/orientation convergence. Spherical agreement does not validate irregular dust morphology. Backscatter depolarization of randomly oriented irregular particles cannot generally be obtained by varying the size distribution of spheres alone.

Material n,k are spectral properties; use traceable original samples, supported interpolation and density/morphology assumptions. An external mixture of independently scattering populations is summed by cross section; an internally mixed particle needs an appropriate effective-medium or explicit morphology model, not an arbitrary average of n,k. Scattering amplitudes must not be coherently added for an incoherent external mixture. Dependent scattering/near-field coupling requires separate qualification against packing fraction, separation, clustering and size/wavelength; high optical depth alone does not establish dense packing.

## 4. From populations to spatial optical properties

For particle populations i in a cell, the independent-scattering closure is

    beta_ext(lambda,x) = sum_i n_i(x) C_ext,i(lambda)
    beta_abs          = sum_i n_i C_abs,i
    beta_sca          = sum_i n_i C_sca,i
    beta_ext          = beta_abs+beta_sca
    omega_0           = beta_sca/beta_ext.

Coefficients beta are m^-1; omega_0 is undefined for zero extinction (native storage may use zero as an inactive value). For fixed composition/number distribution, mass-specific kappa_a=beta_abs/rho_d, kappa_s=beta_sca/rho_d [m²/kg dust]. For a distribution of number weights w_i, kappa_j=(sum_i w_i C_j,i)/(sum_i w_i m_i). Mass fractions and number fractions differ by particle mass. For radius r, effective radius is sum_i w_i r_i³ / sum_i w_i r_i²; it does not uniquely determine optical properties. Continuous distributions replace sums by integrals with the explicitly declared measure (d, log d, etc.).

Let P_i be a single-particle Mueller phase matrix in sr^-1 with integral_4pi P_i,11 dOmega=1. In the current spherical convention,

    P = sum_i (n_i C_sca,i / beta_sca) P_i
    g = integral_4pi cos(theta) P_11 dOmega.

Define no phase distribution where beta_sca=0. The differential scattering operator is beta_sca P, not P weighted by mass or number alone. Native spatial mixtures use the same scattering weights, including rotation of Stokes bases in transport. Tabulation and angular interpolation must converge all Mueller entries, normalization and asymmetry, including narrow forward peaks.

For a finite ray, tau_ext(lambda)=integral beta_ext ds, t_lambda=exp(-tau_ext). If kappa_ext is spatially constant, tau_ext=kappa_ext Sigma where Sigma=integral rho_d ds [kg/m²]. Otherwise integrate the local composition-specific coefficient. tau is dimensionless and wavelength-dependent; a visible-reference loading factor is not a LWIR optical depth. t is uncollided throughput, not total scene transmission including scattered photons. Optical depth 10 leaves exp(-10) approximately 4.54e-5 direct transmission; this says nothing by itself about emitted or in-scattered radiance.

## 5. Vector radiative transfer

At a frozen physical time and wavelength, with scalar extinction and isotropic LTE emission,

    Omega dot grad S(x,Omega) =
        -beta_ext S(x,Omega)
        + beta_sca integral_4pi P(x;Omega,Omega') S(x,Omega') dOmega'
        + j_lambda(x) e_I,

where e_I=(1,0,0,0)^T and P includes the necessary basis rotations. Its intensity normalization uses integral P_11 dOmega=1, not 4pi; do not insert a second 1/(4pi). For an evolving medium the time-dependent equation includes (1/c) partial_t S; frozen snapshots assume optical transit and relevant residence times are short compared with evolution. The general equation may have a matrix extinction and polarized emission; this restricted closure does not handle them. For the current dust model j_lambda=sum_i n_i C_abs,i B_lambda(T_i). A single cell temperature yields j_lambda=beta_abs B_lambda(T_cell). For multiple thermal populations on the same grid, thermal.combine_thermal_populations sums the independently computed coefficients and sources on shared wavelength nodes; the existing direct sightline accepts this combined emissivity. The corresponding full Mueller phase must be derived from those same populations; this adapter does not construct it. All terms have units W m^-4 sr^-1.

A useful intensity energy check for scalar extinction, conservative normalized scattering and suitable reciprocal isotropic populations is

    div F_lambda = 4pi j_lambda - beta_abs integral_4pi I_lambda dOmega,
    F_lambda = integral_4pi Omega I_lambda dOmega.

Scattering redistributes energy and cancels from the integrated balance. Integrate over the modeled domain to compare boundary flux and net thermal/absorption sources; include direct sources and material interfaces consistently. In passive source-free transport, absorption cannot generate radiant energy.

For fixed coefficients and boundary operators, transport is linear in prescribed sources. Tag a path by its originating source and whether it collided with dust. The observed Stokes image is the sum of external-source paths (including their uncollided and dust-scattered portions) and dust-emission paths (including scattering of emitted photons). Surface reflection is part of boundary transport; define path tags carefully when it occurs. A clean scene is the matched boundary/instrument scene with dust removed. Its difference from the dusty scene is signed contrast, not a Stokes vector describing dust alone. The native renderer handles full-order scattering; source tagging or validated subtraction is required for a general external-scattering-only image.

### 5.1 Thermal radiance and exact direct solution

    B_lambda(T) = 2 h c²/lambda^5 / expm1(h c/(lambda k_B T))
    pi integral_0^infinity B_lambda(T) d lambda = sigma_SB T^4.

This is spectral blackbody radiance of both polarizations. Kirchhoff emission is proportional to absorption, not extinction. For a ray parameter s measured from observer into the scene, let tau(s)=integral_0^s beta_ext ds'. The exact uncollided term is

    S_direct = exp(-tau(L)) S_boundary
               + e_I integral_0^L j_lambda(s) exp(-tau(s)) ds.

For a uniform cell with optical depth delta_tau and beta_ext>0, its uncollided outgoing emission before foreground attenuation is (beta_abs/beta_ext) B_lambda(T) [-expm1(-delta_tau)]. Sum these contributions attenuated by foreground cells or evaluate far-to-near recurrence. Vacuum gives identity, conservative scattering gives zero local emission. In a pure absorbing isothermal slab, I=B_bg t+B_dust(1-t); the sign of I-B_bg follows B_dust-B_bg. For unequal temperatures layer order matters. In a scattering medium this is only the uncollided part; total emitted intensity also includes paths scattered into the viewing direction. The existing finite sightline operator provides this exact piecewise-constant reference using native voxel intersections.

### 5.2 Isothermal equilibrium complement

For an isotropic reciprocal medium with constant temperature T, put every boundary in equilibrium with unpolarized B_lambda(T). For an opaque diffuse surface, this means both reflection and emission eps*B, not setting all emitters to B regardless of emissivity. The equilibrium solution is S=B e_I. Define H as the cold-volume native response to unit equilibrium boundary sources, with the identical reflection operators. Then

    S_dust_emitted = B_lambda(T) (e_I-H).

This follows by linearity, includes all scattering orders and surface reflections, and is exact for the declared model. It is not an external-scattering-only image. With unequal environment sources, an independently computed external response can be added to the isothermal dust term. Retain signed Monte Carlo residuals. A single H does not determine emission from spatially varying T: generally one needs an absorption-response kernel over source position or a native volumetric emissive path integral.

### 5.3 Spatial temperature: next native capability

For fixed optical properties and boundary operators, the dust-emission response is a linear functional of j, equivalently of B(x) with absorption weighting. Denote the sensor's adjoint absorption-response vector for cell i by W_i. Then

    S_dust_emitted = sum_i W_i B_lambda(T_i)
    sum_i W_i = e_I-H.

An admissible native path-tracing implementation can accumulate a thermal source at collision sampling events using the appropriate absorption/majorant weight, current Mueller throughput and local Planck radiance, or expose the equivalent adjoint absorption responses. The exact weight must be derived for the native free-flight/null-collision estimator, including survival bias, Russian roulette, spectral and polarization conventions. Do not add an absorption event on top of an already survival-weighted estimator without deriving its expectation. Do not replace a mixed-temperature field by a mean temperature, partition the scene into independently cold subclouds, or apply the equilibrium complement independently to cells: those operations change transport or lose path information. For mixed species at different temperatures use the absorption-weighted source sum, not number-weighted temperature. Direct integration, isothermal sum rule and independently solved mixed-layer cases are acceptance witnesses; the pinned native kernel does not yet have an admitted spatial-emission path.

#### Real-event emission estimator for the pinned native kernel

For a monochromatic flight, delta tracking samples a real extinction event at s with density T(s) beta_ext(s); the integral of the local emissive source can therefore be estimated by adding j_lambda(s)/beta_ext(s) at that real event, and zero on escape. Indeed,

    E[1_event j_lambda(X)/beta_ext(X)] =
        integral_0^L T(s) j_lambda(s) ds.

With accumulated Mueller throughput M before the collision, add M e_I j_lambda/beta_ext to the sensor Stokes estimate in the appropriate propagation basis. Continue the same path using the existing survival-biased scattering weight omega_0 and phase sampling. A purely absorbing cell contributes emission and then has zero continued scattering weight; a conservative scatterer contributes no local thermal emission. The repeated conditional expectation yields the scattering-order expansion of the same RTE; no extra absorption event is needed. Russian roulette weights must be applied before sampling that flight. The estimator can equivalently add emission at majorant events with a different sampling density; the two estimators must not be combined.

Pinned Eradiate revision a45f3a6b486f01b7f802ff3c9b55590b960bf6aa, src/eradiate_plugins/integrators/eovolpath.cpp: the real-event branch already multiplies the tracking throughput by sigma_s/sigma_t for the nonspectral case; the monochromatic spectral-tracking path has the same real-event ratio after its distance and event PDF factors cancel. Consequently emission must use the pre-scattering throughput, not the post-albedo throughput. A candidate extension should initially be restricted to monochromatic scalar extinction, standard path tracing (no DDIS/PBS/NLE), and explicit source-only or combined acquisition. Accumulate emission immediately after real-event detection, before scattering-depth termination of the next bounce and before applying albedo; preserve ray-validity for source-only paths, existing roulette and Mueller conventions. General spectral channels and other sampling modes require separately derived weights. The source grid is j/beta_ext, not j/beta_abs or blackbody radiance alone.

A revision-pinned candidate patch adds a medium-local collision_source volume and an opt-in eovolpath thermal_emission mode. The scene adapter requires matched optical cells/emissivity and checks native coefficients against the spatial model. The extension adds pre-albedo emission after the monochromatic delta tracker returns a real event; default release-wheel rendering is unchanged. Source-built tests are opt-in. Until native tests pass this is an unadmitted experimental implementation.

The shared collision_source_radiances and native_collision_source_volume adapters in thermal.py now derive/store this radiance from the existing optical population and emissivity, also reused by the direct emissivity sightline. Empty cells carry zero. Native storage rounds to float32; extinction and source must come from the same cell geometry and wavelength, with representability checks. This is preparation only, not an assertion that the pinned renderer transports volume emission. Native integration must verify pure absorption, conservative scattering, mixed temperatures, isothermal complement (all Stokes), source superposition, and independent mixed scattering cases before admission. Reference: [PBRT 4e, Volume Scattering Integrators](https://www.pbr-book.org/4ed/Light_Transport_II_Volume_Rendering/Volume_Scattering_Integrators) (different native estimator details must be respected).

### 5.4 Probability transport and inverse perception

The same RTE admits a path-space integral (Veach, 1997) or a stochastic free-flight representation (Steinacker et al., 2013). For an oriented straight flight of length L, survival T(s)=exp(-integral_0^s beta_ext du). The first-event probability densities per unit length are

    p_abs(s) = T(s) beta_abs(s)
    p_sca(s) = T(s) beta_sca(s)
    P_no_event = T(L)
    integral_0^L (p_abs+p_sca) ds + P_no_event = 1.

A collision terminates or redirects the flight; repeat with the local scattering operator and boundary conditions. These are probabilities for physical extinction events, not probabilities of detecting photons or a posterior over dust mass. In the current scalar-extinction closure, the same first-event law applies before accounting for polarization-dependent scattering directions. Null collisions in a numerical sampler are not physical dust interactions. Use the existing ray geometry and optical coefficients; a piecewise-constant segment of depth delta_tau has event probability -expm1(-delta_tau), apportioned by beta_abs/beta_ext and beta_sca/beta_ext. The finite-ray implementation optionally returns all three first-event probabilities with direction start-to-end. This is an exact analytic reference conditional on the discretized medium, not a simulation of later collisions.

For fixed physical state z, let gamma describe source identity, wavelength, emission point/direction, scattering/reflection history and camera response. A positive detector channel has a nonnegative contribution measure M_p(d gamma | z); expected signal is its integral Y_p. Equivalently sample paths from proposal q and estimate Y_p=E_q[f_p(gamma,z)/q(gamma)] where the contribution density f_p is defined relative to the chosen path measure. Signed Stokes Q,U,V are observables/weights, not probabilities. Importance sampling weights are not physical path probabilities. For positive nonzero Y_p, normalize M_p/Y_p to obtain the detector-signal-weighted path distribution. Photon-count fractions require photon-count weighting rather than energy radiance weighting. Zero signal leaves that conditional distribution undefined.

Distinguish ground-truth observables:
- Geometric first-interaction probability 1-T for a specified ray/wavelength; absorption and scattering partition it.
- Dust-associated detected-signal fraction: the contribution from paths originating in dust thermal emission or involving at least one real dust scattering, divided by total detected signal. These event categories must be disjoint; photons absorbed and terminated do not arrive at the sensor. Retain source and scattering-order tags and distinguish other atmospheric species and surface reflections.
- Latent physical state (mass column, extinction spectrum, size/composition and temperature); a posterior p(z|y) proportional to p(y|z)p(z) requires a declared prior and a camera likelihood including blur, spectral response, exposure and noise. Posterior uncertainty, physical input variability and Monte Carlo integration error are distinct.

The two-source formula I=J T+B(1-T) is the exact monochromatic pure-absorption isothermal limit, not a general LWIR scattering law. In that limit the dust-associated signal fraction is B(1-T)/(J T+B(1-T)), which generally differs from 1-T. In the 1–50 micrometre diameter and 8–14 micrometre wavelength range the sphere size parameter spans approximately 0.22–19.6; scattering can matter and must be evaluated using the existing material/size-dependent coefficients rather than assumed away.

Reference versus generation: the native full-Stokes transport is the reference. An analytic compositor is admissible only within its validated domain; LUTs, reduced transport and learned emulators must predict the same source-resolved observables from the same state. Benchmark accuracy, energy/source consistency, held-out material/loading/geometry/temperature regimes, uncertainty calibration, runtime and memory before accepting an acceleration. Surrogate uncertainty must include approximation error; out-of-support states remain explicit. No optimal-transport cost or mass-preserving map between light-source and sensor distributions is assumed: absorption, emission and sensor selection change the measure. Any optimal-transport or inverse-inference method is downstream of this forward model.

References: [Veach, Robust Monte Carlo Methods for Light Transport Simulation (1997), ch. 8](https://graphics.stanford.edu/papers/veach_thesis/); [Steinacker, Baes & Gordon (2013), dust radiative transfer](https://doi.org/10.1146/annurev-astro-082812-141042); [Physically Based Rendering, 4th ed., volume scattering processes](https://www.pbr-book.org/4ed/Volume_Scattering/Volume_Scattering_Processes), [transmittance](https://www.pbr-book.org/4ed/Volume_Scattering/Transmittance).

### Spatial reconstruction and resolution

Parcel multiplicities are statistical weights, not a claim that a representative parcel is a physical grain. Nearest-cell deposition is the piecewise-constant histogram limit of reconstruction. For a particular nonnegative additive quantity with parcel weights w_i (for example represented solid volume), the local effective support is N_eff=(sum w_i)^2/sum w_i^2. It equals the parcel count for equal weights, and approaches one when one parcel dominates. This is a concentration-of-weights diagnostic, not a confidence interval: correlations in trajectories and source injection also matter. Optical support must be evaluated with wavelength-specific absorption/scattering weights, not assumed equal to solid-volume support.

Refinement must separately converge the carrier mesh/time step, stochastic particle population, reconstruction bandwidth, radiative spatial discretization, and spectral/angular/Monte Carlo sampling. A fine grid alone cannot recover a sub-grid physical concentration. A candidate conservative kernel reconstruction uses nonnegative cell integrals K_ic with sum_c K_ic=1 for each retained parcel, depositing each population's number, mass and absorption-weighted emission with the same weights. Boundary handling must respect the accessible fluid domain and no artificial transport across solids; the bandwidth should be inferred from native ensemble dispersion and independent refinement, not selected to make an attractive plume. References: [STILT-R v2, kernel density reconstruction](https://doi.org/10.5194/gmd-11-2813-2018); [Grid projected kernel density reconstruction](https://www.sciencedirect.com/science/article/pii/S1364815224000690). A sparse multiresolution storage or native NanoVDB transport backend can preserve the same coefficients while reducing empty-space work; storage compression and physical smoothing are distinct. [NanoVDB documentation](https://www.openvdb.org/documentation/doxygen/NanoVDB_FAQ.html). Admit against the same direct and multiple-scattering Stokes references, including thermal sources and camera poses.

## 6. Thermal state and boundary conditions

Temperature is a physical input until a separately qualified energy model is available. A candidate lumped isothermal particle balance (valid only with a small internal thermal Biot number and justified coefficients) is

    m_p c_p dT_p/dt = h_c A_s (T_g-T_p)
                       + integral C_abs(lambda) [integral I_lambda dOmega
                                                 - 4pi B_lambda(T_p)] d lambda
                       + P_other,

where A_s=pi d², h_c is a convective heat-transfer coefficient, c_p specific heat, and P_other represents justified contact/latent or other energy terms. This uses absorption rather than extinction for heating and emission. Assess thermal relaxation time relative to transport and contact, heat capacity, gas temperature, sunlight, ground contact and moisture before imposing a closure. The convection-only constant-coefficient reference is implemented as an analytical verification oracle, not a replacement for a native thermal cloud.

For a sphere in a continuum gas, L_c=V/A_s=d/6. With explicit constant h_c and material properties, Bi=h_c d/(6 k_p), thermal capacitance C_p=m_p c_p and relaxation time tau_T=C_p/(h_c A_s)=rho_p c_p d/(6h_c). The exact constant-bath solution is

    T_p(t+dt) = T_p(t) + (T_g-T_p(t)) [1-exp(-dt/tau_T)],
    Q_p = C_p (T_g-T_p(t)) [1-exp(-dt/tau_T)], Q_g=-Q_p.

Use expm1 for short steps. The reference screens Bi<=0.1 (not a guaranteed error bound); conduction alone in a stationary infinite continuum gas gives Nu=h_c d/k_g=2 by the spherical Laplace solution. A Ranz–Marshall-type forced-convection closure modifies Nu with Re and Pr, but must be admitted in its actual continuum regime. Check Kn=lambda_mfp/d before using continuum heat transfer; a Cunningham drag correction is not a heat-transfer correction. Pinned OpenFOAM thermoCloud (ThermoParcel::calcHeatTransfer) implements Ranz–Marshall convection with analytical integration, the local surface-property correction and carrier enthalpy transfer. The dry-solid parcelInBox qualification adapter uses the native multicomponent carrier, a single stationary 100 µm representative solid at 301 K in 300 K dry air, explicit illustrative solid properties, and five native exports through 0.05 s. The near-equilibrium constant-coefficient oracle is qualified against the pinned JANAF/Sutherland dry-air coefficients with a predeclared 0.02 K tolerance. Native VTK T then enters the existing absorption-weighted LTE optical bridge. One-way heat transfer is a deliberate reference limit; neither carrier energy feedback nor the full plume is admitted by this fixture. Native OpenFOAM thermal-cloud evolution should own the real update, including local carrier T, transport, heat transfer model, material properties and feedback; the current frozen incompressible plume lacks that thermal state. Do not populate missing temperatures with the diagnostic isothermal cases. References: Incropera et al., Fundamentals of Heat and Mass Transfer, 6e, §5.2; [OpenFOAM Foundation heatTransferModel](https://cpp.openfoam.org/dev/classFoam_1_1heatTransferModel.html).

For a native thermal parcel export, T_i is an explicit VTK point field. The per-cell independent-sphere optical and source closure uses the same native parcel positions, multiplicities and spectral absorption cross sections:

    beta_abs(lambda,c) = sum_i n_i C_abs,i(lambda)/V_c,
    j_lambda(c) = sum_i n_i C_abs,i(lambda) B_lambda(T_i)/V_c.

Never substitute the arithmetic mean particle temperature into Planck's nonlinear law. The exact-temperature parcel adapter now produces the existing BulkOptics and collision-source inputs, and the native snapshot audit supports explicit required T. This interface is a coupling preparation, not a claim that current CFD exports contain thermal fields or that feedback has been run. Further spectral heating must use the angular mean radiation from the same RTE and resolved spectral coverage; a camera's LWIR band alone cannot determine total heat exchange.

For an opaque diffuse surface with spectral emissivity eps in [0,1], absorptivity=eps and hemispheric reflectance=1-eps:

    I_out(lambda) = eps B_lambda(T_s)
                    + (1-eps)/pi integral_hemisphere I_in(lambda,Omega') cos(theta') dOmega'.

A Lambertian depolarizing boundary is a restricted BRDF; specular and polarized reflections require a passive reciprocal Mueller BRDF with corresponding directional Kirchhoff emission. An isothermal surface in an isotropic blackbody field returns the same radiance regardless of eps. A prescribed hemispheric ground/sky radiance is a directional boundary approximation, not an explicit terrain/sky solution. For realistic illumination account for atmosphere, solar direction/spectrum, sky radiance, ground/vehicle emissivity and reflected external radiation without counting ground reflection twice. The current helper builds an opaque native diffuse surface; heterogeneous temperatures, realistic boundaries and atmospheric spectral absorption still need full scene qualification.

## 7. Camera, spectral response and polarization

Native acquisition is monochromatic. For pixel p with calibrated optical weighting/etendue G_p(lambda), spectral energy responsivity w_c(lambda), and a declared exposure/gain convention,

    Y_cp = integral w_c(lambda) G_p(lambda) I_lambda,p d lambda.

For a photon-counting channel, use QE(lambda) lambda/(hc) and the corresponding exposure/area/solid-angle factor; an uncooled thermal detector needs its energy-response calibration. Distinguish linear raw sensor response from brightness temperature, AGC, nonlinear display values and RGB tonemapping. Integrate signed Stokes components on a common basis. Rays must use actual camera pose, FOV, projection, clipping and modeled volume intersections, including viewpoints inside the volume. A perspective pixel integrates over its finite footprint; central-ray tau is a diagnostic, not necessarily pixel-averaged transmission.

For a passive idealized linear diattenuator, intensity transmittances T_parallel,T_perp in [0,1] at angle theta give

    I_f = 1/2 [(T_parallel+T_perp) I
                +(T_parallel-T_perp)(Q cos(2theta)+U sin(2theta))].

Apply the spectral Mueller response before integrating, including any filter emission/reflection in actual thermal sensor signals. Define DoLP=sqrt(Q²+U²)/I for positive I and AoLP=atan2(U,Q)/2 when linear polarization is nonzero; Stokes physicality I>=sqrt(Q²+U²+V²), I>=0. Signed estimates outside the physical cone may reveal statistical or numerical errors; do not silently project them. For fixed ROI and weights, R(theta)=100(1-Y_f/Y_0) is undefined at zero denominator. For an ideal filter unpolarized attenuation is 50%; the selective increment is R-50 percentage points. The ideal maximum over one common angle is 50[1+sqrt(Q_sum²+U_sum²)/I_sum], using the same linear spectral/pixel weights. Per-pixel maxima are not achievable by one global analyzer in general. Retain unfavorable orientations and use independent conditions for confirmation of selected angles.

Band-effective direct transmission for a declared background spectrum J_lambda and nonnegative weights is

    t_eff = integral w G J_lambda t_lambda d lambda /
            integral w G J_lambda d lambda.

It is not a universal material property; retain spectral t for reuse and report zero-signal undefined ratios. For no-scattering blackbody slabs, the common scalar composite J t+A(1-t) is a conditional monochromatic limit; broad bands, nonuniform temperature and multiple scattering require the full source decomposition. Lookup tables must declare their state axes and qualified interpolation domain. Dataset products and visualizations never replace radiometric evidence.

## 8. Numerical qualification and uncertainty

Separate (i) arithmetic/storage precision, (ii) discretization/truncation, (iii) Monte Carlo uncertainty, (iv) physical input and model-form uncertainty. A finite refinement difference is not automatically a rigorous error bound; a confidence interval conditional on one model does not quantify material uncertainty. Compare absolute I,Q,U,V, optical coefficients and energy/conservation as well as ratios, with explicitly selected tolerances and resources before runs. Independent replicates or paired comparisons must be distinguished. Use ratios of pooled radiances and propagate their covariance, not an average of percentages. Hold material, source mass, geometry, camera and illumination fixed when independently refining parcel sampling, grid, size, wavelength, angular quadrature and Monte Carlo budget. Escalate only when a specific gate remains unresolved. Record wall time, memory, seed and data/solver hashes. Numerical agreement alone is not field validation.

| Model contract | Canonical implementation | Independent checks / limits |
|---|---|---|
| Carrier and parcels | OpenFOAM, coupling.py, mass_history.py | mass inventories, native snapshot and boundary/mesh checks; prescribed entrainment |
| Particle microphysics | particles.py, certified_particles.py, population.py | analytic limiting kernels and exact conservation; not a general population solver |
| Cross sections and spectral population | scattering.py, phase.py, aerosol.py, material_data.py, longwave_data.py | Mie/DDA comparison, material provenance, passive balance, size/spectral convergence |
| Mueller transport | polarization.py, spatial_phase.py, transport.py, imaging.py | normalized phase, signed Stokes basis, native independent slab/volume cases, equilibrium |
| Thermal | thermal.py, certified_thermal.py, transport.direct_spectral_sightline | Stefan–Boltzmann, nonuniform direct slabs, opaque surface balance, native isothermal complement; full spatial emission unresolved |
| Instrument and output | instrument.py, cloud_acquisition.py, stokes_archive.py | analyzer limits, spectral cancellation, raw radiance, held-out conditions; calibrated response remains a separate gate |
| Planetary interfaces | aerosol.py, socrates.py, planetary_scene.py | [aerosol exchange](planetary-aerosols.md), [scene rendering](scene-rendering.md); no duplicated climate solver |

For evidence and remaining work use the research program, not this theory table as a test-pass ledger.

## 9. References and maintenance

- Steinacker, Baes & Gordon (2013), [Three-Dimensional Dust Radiative Transfer, §2.2](https://ned.ipac.caltech.edu/level5/March15/Steinacker/Steinacker2.html): independent grain mixtures and thermal source summation. The radiative equilibrium example is not an assumption of terrestrial gas-particle thermal equilibrium.
- [OpenFOAM modular Lagrangian framework](https://doc.cfd.direct/openfoam/lagrangian/): native coupled carrier-particle heat transfer; evaluate the selected revision and regime before using Ranz–Marshall.


- Mishchenko, M. I. (2002), [Vector radiative transfer equation for arbitrarily shaped and arbitrarily oriented particles: a microphysical derivation from statistical electromagnetics](https://www.giss.nasa.gov/pubs/abs/mi05300q.html).
- [Polarized radiative transfer simulations: tutorial review and upgrades of the vector discrete ordinate radiative transfer computational tool](https://doi.org/10.3389/frsen.2022.880768).
- [International Polarized Radiative Transfer benchmark](https://www.libradtran.org/iprt/doku.php?id=benchmarks:benchmarks).
- [Eradiate native integrator documentation](https://eradiate.readthedocs.io/projects/mitsuba/stable/generated/plugins_integrators.html); compare the actual pinned kernel source and locks before implementation.
- Material-specific, native-solver and empirical references are tracked in [research program](research-program.md), [engine ownership](engine-ownership.md) and reference data metadata.

Maintenance rule: when an equation, convention, physical closure or validity domain changes, update this specification and its linked implementation/independent tests in the same change; identify assumptions and source. Keep experiment results and run IDs in the research program, not duplicated here. New capability requires an explicit physics contract, analytic/independent reference and measured qualification. Preserve the primary polarization objective and all prior supported capabilities.
