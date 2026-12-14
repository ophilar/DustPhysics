"""Thermal source adapter for supplied dust temperature fields.

Assumes local thermal equilibrium for each isotropic parcel or population.
Temperature comes from explicit prescribed fields or a qualified native
thermal state, not an inferred radiative equilibrium. SI spectral quantities are per
metre of vacuum wavelength, not per micrometre or frequency.
"""
from math import exp, expm1, isfinite, log
from scipy.constants import h, c, k


def planck_contrast_factor(x_hot,delta,x_cold,expm1_fn):
    """(B_hot-B_cold)/B_hot; delta=x_cold-x_hot without subtraction."""
    return -expm1_fn(-delta)/-expm1_fn(-x_cold)


def planck_wavelength(wavelength_m, temperature_k):
    """Blackbody spectral radiance (W m^-3 sr^-1), both polarizations."""
    if not all(isfinite(v) and v>0 for v in (wavelength_m, temperature_k)):
        raise ValueError("Require positive finite wavelength and temperature")
    # Evaluate in log space to avoid overflowing the Wien denominator.
    x = (h*c/k)/wavelength_m/temperature_k
    if x == float("inf"):
        return 0.
    if x <= 0:
        raise ArithmeticError("Planck exponent outside representable range")
    denominator = x + log(-expm1(-x)) if x > 50 else log(expm1(x))
    value = exp(log(2*h*c*c)-5*log(wavelength_m)-denominator)
    if not isfinite(value):
        raise ArithmeticError("Spectral radiance outside representable range")
    return value


def planck_contrast(wavelength_m,first_k,second_k,*,first_radiance=None,second_radiance=None):
    """Signed B(first)-B(second), preserving small temperature contrasts."""
    if not all(isfinite(v) and v>0 for v in (wavelength_m,first_k,second_k)):
        raise ValueError("Require positive finite wavelength and temperatures")
    if first_k==second_k:
        return 0.
    hot,cold=max(first_k,second_k),min(first_k,second_k)
    hot_radiance=first_radiance if first_k>second_k else second_radiance
    if hot_radiance is None:
        hot_radiance=planck_wavelength(wavelength_m,hot)
    if hot_radiance==0.:
        return 0.
    x_hot=(h*c/k)/wavelength_m/hot
    x_cold=(h*c/k)/wavelength_m/cold
    delta=x_hot*((hot-cold)/cold)
    contrast=hot_radiance*planck_contrast_factor(x_hot,delta,x_cold,expm1)
    return contrast if first_k>second_k else -contrast


def thermal_sources(grid, cells, temperatures_k):
    """Return cell -> wavelength -> j_lambda (W m^-4 sr^-1).

    j_lambda = beta_abs B_lambda(T); scattering contributes to extinction
    but is not thermal absorption. Require an explicit temperature for each
    populated optical cell, even if its absorption is zero.
    """
    from .coupling import BulkOptics
    from .transport import optical_coefficients
    if set(cells)!=set(temperatures_k):
        raise ValueError("Temperature field must match optical cells exactly")
    result = {}
    for index, rows in cells.items():
        if len(index)!=3 or not all(type(i) is int and 0<=i<n for i,n in zip(index,grid.shape)):
            raise ValueError("Invalid thermal cell index")
        t=temperatures_k[index]
        if not isfinite(t) or t<=0:
            raise ValueError("Require positive finite cell temperature")
        values={}
        for row in rows:
            if not isinstance(row,BulkOptics):
                raise TypeError("Require BulkOptics coefficients")
            w=row.wavelength_m
            if w in values:
                raise ValueError("Duplicate thermal wavelength")
            _,a,_=optical_coefficients([row],w)
            value=a*planck_wavelength(w,t)
            if not isfinite(value):
                raise ArithmeticError("Thermal source outside representable range")
            values[w]=value
        if not values:
            raise ValueError("Require nonempty optical spectrum")
        result[index]=values
    return result


def combine_thermal_populations(grid, populations):
    """Combine independently scattering populations at their own temperatures.

    Each input pair is (cell optical spectra, cell temperatures in K), on
    the same grid. Coefficients already refer to the full cell volume.
    Return aggregate cell BulkOptics and summed spectral emissivity j.
    This is a local LTE source/optical closure, not a phase or heat solver.
    """
    from math import fsum
    from .coupling import BulkOptics
    from .transport import optical_coefficients
    terms={}
    for cells, temperatures in populations:
        cells={index:tuple(rows) for index,rows in cells.items()}
        sources=thermal_sources(grid,cells,temperatures)
        for index,rows in cells.items():
            cell=terms.setdefault(index,{w:[] for w in sources[index]})
            if set(cell)!=set(sources[index]):
                raise ValueError("Overlapping populations require matching spectral nodes")
            for row in rows:
                w=row.wavelength_m
                cell[w].append((row.extinction_m_inv,row.absorption_m_inv,
                                row.scattering_m_inv,sources[index][w]))
    combined={}
    emission={}
    for index,cell in terms.items():
        combined[index]=[]
        emission[index]={}
        for w, contributions in sorted(cell.items()):
            e,a,s,j=(fsum(values) for values in zip(*contributions))
            row=BulkOptics(w,e,a,s)
            optical_coefficients([row],w)
            if not isfinite(j):
                raise ArithmeticError("Mixture emissivity outside representable range")
            combined[index].append(row)
            emission[index][w]=j
    return combined,emission


def population_emissivity(weighted, volume_m3, wavelength_m, absorption):
    """Exact-size/temperature LTE source from supplied absorption areas (m²)."""
    from math import fsum
    if not isfinite(volume_m3) or volume_m3<=0:
        raise ValueError("Require positive finite population volume")
    if not isfinite(wavelength_m) or wavelength_m<=0:
        raise ValueError("Require positive finite wavelength")
    radiances={}
    for (d,t),number in weighted.items():
        if not isfinite(d) or d<=0 or not isfinite(number) or number<0:
            raise ValueError("Invalid thermal population")
        if d not in absorption or not isfinite(absorption[d]) or absorption[d]<0:
            raise ValueError("Require finite nonnegative absorption cross section")
        if t not in radiances:
            radiances[t]=planck_wavelength(wavelength_m,t)
    value=fsum(number*absorption[d]*radiances[t]
               for (d,t),number in weighted.items())/volume_m3
    if not isfinite(value) or value<0:
        raise ArithmeticError("Parcel emissivity outside representable range")
    return value


def population_spectral_sources(weighted, volume_m3, spectrum, preparation):
    from .scattering import SphereCase, sphere_cross_sections
    values={}
    sizes={d for d,t in weighted}
    for sample in spectrum:
        w=sample.wavelength_m
        absorption={}
        for d in sizes:
            case=SphereCase(d/2,w,sample.n,sample.k)
            absorption[d]=sphere_cross_sections(case,preparation.sphere(case))[1]
        values[w]=population_emissivity(weighted,volume_m3,w,absorption)
    return values


def parcel_thermal_optics(parcels, grid, spectrum, *, preparation=None):
    """Shared optical closure and absorption-weighted LTE emission per cell.

    Every representative parcel must carry explicit T, including parcels
    with zero multiplicity. Preserve exact temperatures; a mean T followed
    by Planck evaluation is generally not equivalent. The native carrier
    owns temperature evolution. Output matches collision_source_radiances
    and the existing polarized native renderer's thermal source interface.
    """
    from math import fsum
    from .coupling import ParcelBins, spatial_optics, validated_optical_spectrum
    from .scattering import MiePreparation
    bins=parcels if isinstance(parcels,ParcelBins) else ParcelBins(parcels,grid)
    if bins.grid!=grid:
        raise ValueError("Thermal parcels belong to another grid")
    spectrum=validated_optical_spectrum(grid.cell_volume_m3,spectrum)
    for items in bins.cells.values():
        if any(p.temperature_k is None for p in items):
            raise ValueError("Require native temperature for every populated parcel")
    if preparation is None:
        sizes={p.diameter_m for items in bins.cells.values() for p in items}
        preparation=MiePreparation.for_spectrum(len(sizes),len(spectrum))
    cells=spatial_optics(bins,grid,spectrum,solve=preparation.sphere)
    sources={}
    for index,items in bins.cells.items():
        groups={}
        for p in items:
            groups.setdefault((p.diameter_m,p.temperature_k),[]).append(p.multiplicity)
        weighted={key:fsum(counts) for key,counts in groups.items()}
        sources[index]=population_spectral_sources(weighted,grid.cell_volume_m3,spectrum,preparation)
    return cells,sources


def hierarchical_thermal_optics(leaves, grid, spectrum, *, preparation=None):
    """Exact size/temperature populations on admitted disjoint dyadic leaves.

    Use the same optical and LTE source closure as ordinary parcel cells.
    The reconstruction's solid-volume L1 bound is not an emission bound.
    """
    from math import fsum
    from .coupling import hierarchical_optics, validated_optical_spectrum
    from .reconstruction import dyadic_groups
    from .scattering import MiePreparation
    dyadic_groups(grid,leaves)
    spectrum=validated_optical_spectrum(grid.cell_volume_m3,spectrum)
    counts={}
    sizes=set()
    for key,row in leaves.items():
        groups={}
        for (d,t),number in row.items():
            if not isfinite(d) or d<=0 or not isfinite(t) or t<=0 or not isfinite(number) or number<0:
                raise ValueError("Invalid thermal population")
            groups.setdefault(d,[]).append(number)
            sizes.add(d)
        counts[key]={d:fsum(values) for d,values in groups.items()}
    if preparation is None:
        preparation=MiePreparation.for_spectrum(len(sizes),len(spectrum))
    cells=hierarchical_optics(counts,grid,spectrum,solve=preparation.sphere)
    sources={key:population_spectral_sources(row,grid.cell_volume_m3*8**key[0],
                                            spectrum,preparation)
             for key,row in leaves.items()}
    return cells,sources


def diffuse_thermal_boundary(emissivity, blackbody_radiance):
    """Native opaque Lambertian boundary with Kirchhoff-consistent emission.

    Supply spectral blackbody radiance (SI), or unit radiance for an
    equilibrium response. Reflectance is 1 - emissivity. This is a
    depolarizing diffuse surface model, not a general polarized BRDF.
    """
    if not isfinite(emissivity) or not 0<=emissivity<=1:
        raise ValueError("Require emissivity in [0, 1]")
    if not isfinite(blackbody_radiance) or blackbody_radiance<0:
        raise ValueError("Require finite nonnegative blackbody radiance")
    boundary={"bsdf":{"type":"diffuse","reflectance":1-emissivity}}
    if emissivity and blackbody_radiance:
        boundary["emitter"]={"type":"area","radiance":emissivity*blackbody_radiance}
    return boundary


def collision_source_radiances(cells, sources, wavelength_m):
    """Local real-extinction-event source j/beta_ext in W m^-3 sr^-1.

    The caller supplies matched coefficients and LTE emissivity from the
    same populations. This is the source weight BEFORE albedo weighting
    of the continued path, not an emitter or a multiple-scattering solve.
    """
    from .transport import optical_coefficients
    if not isfinite(wavelength_m) or wavelength_m<=0:
        raise ValueError("Require positive finite wavelength")
    if set(cells)!=set(sources):
        raise ValueError("Emissivity field must match optical cells exactly")
    result={}
    for index,rows in cells.items():
        e,a,_=optical_coefficients(rows,wavelength_m)
        values=sources[index]
        if wavelength_m not in values:
            raise ValueError("Missing thermal wavelength")
        j=values[wavelength_m]
        if not isfinite(j) or j<0:
            raise ValueError("Require finite nonnegative spectral emissivity")
        if a==0 and j!=0:
            raise ValueError("Nonabsorbing population cannot emit in LTE")
        value=j/e if e else 0.
        if not isfinite(value) or (j!=0 and value==0):
            raise ArithmeticError("Collision source outside representable range")
        result[index]=value
    return result


def native_collision_source_volume(grid, cells, sources, wavelength_m):
    """Prepare real-collision source radiance on the shared native grid.

    The opt-in source-built Eradiate thermal extension consumes this field;
    the unmodified release wheel does not.
    The optical volume must be built from the same cells and wavelength.
    """
    values=collision_source_radiances(cells,sources,wavelength_m)
    return _native_thermal_grid(grid,values,quantity="Collision source radiance")


def native_source_volume(grid, sources, wavelength_m):
    """Store emissivity in a native grid volume; not a Mitsuba emitter.

    Queries are float32, with explicit rejection of over/underflow. No
    native transport emission support or polarized propagation is implied.
    """
    if not isfinite(wavelength_m) or wavelength_m<=0:
        raise ValueError("Require positive finite wavelength")
    values={}
    for index,spectrum in sources.items():
        if wavelength_m not in spectrum:
            raise ValueError("Missing thermal wavelength")
        values[index]=spectrum[wavelength_m]
    return _native_thermal_grid(grid,values,quantity="Thermal source")


def _native_thermal_grid(grid, values, *, quantity):
    import numpy as np
    from .transport import native_grid_volume, native_float32, MAX_OPTICAL_VOLUME_BYTES
    from math import prod
    if prod(grid.shape)*4>MAX_OPTICAL_VOLUME_BYTES:
        raise ValueError("Thermal volume budget exceeded")
    array=np.zeros(tuple(reversed(grid.shape))+(1,),dtype=np.float32)
    for index,value in values.items():
        if len(index)!=3 or not all(type(i) is int and 0<=i<n for i,n in zip(index,grid.shape)):
            raise ValueError("Invalid thermal cell index")
        if not isfinite(value) or value<0:
            raise ValueError("Invalid thermal source")
        array[tuple(reversed(index))+(0,)]=native_float32(value,quantity=quantity)
    return native_grid_volume(grid,array)


def isothermal_emission_from_boundary_response(wavelength_m, temperature_k,
                                               unit_boundary_stokes):
    """Recover emitted Stokes radiance of an isothermal reciprocal medium.

    For scalar absorption and reciprocal normalized spherical Mueller
    scattering, isotropic unpolarized blackbody radiation is the LTE
    equilibrium solution. Set the external environment to unit radiance
    and every opaque surface to its unit-temperature equilibrium source
    (emissivity times unit radiance, retaining its reflection operator),
    with volume emission disabled. Let H be the resulting native Stokes image.
    The source-only thermal response is B_lambda(T) * (e_I - H), where
    e_I = (1,0,0,0). The boundary response must include *all* scattering
    orders and all boundary equilibrium sources, with no additional
    illumination.

    Valid for uniform medium temperature, not an arbitrary temperature
    field or dichroic/magneto-optical medium. The subtraction retains
    Monte Carlo error, including possible small negative estimates. No
    clipping, renormalization or fabricated physical cone projection.
    Return SI spectral radiance per metre of vacuum wavelength.
    """
    import numpy as np
    boundary=np.asarray(unit_boundary_stokes,dtype=np.float64)
    return isothermal_boundary_emission(boundary,planck_wavelength(wavelength_m,temperature_k))


def isothermal_boundary_emission(boundary,radiance):
    import numpy as np
    if boundary.ndim<1 or boundary.shape[-1]!=4 or not np.all(np.isfinite(boundary)):
        raise ValueError("Require finite unit-boundary Stokes response (...,4)")
    residual=-boundary
    residual[...,0]+=1.
    return radiance*residual


def isothermal_cloud_acquisition(wavelength_m, *, dust_k, environment_k, unit_boundary):
    """Return total observed, clean ambient and dust-only emitted Stokes radiance."""
    import numpy as np
    boundary=np.asarray(unit_boundary,dtype=np.float64)
    ambient=planck_wavelength(wavelength_m,environment_k)
    dust=planck_wavelength(wavelength_m,dust_k)
    emitted=isothermal_boundary_emission(boundary,dust)
    observed=planck_contrast(wavelength_m,environment_k,dust_k,first_radiance=ambient,second_radiance=dust)*boundary
    observed[...,0]+=dust
    clean=np.zeros_like(boundary)
    clean[...,0]=ambient
    return observed,clean,emitted


def thermal_acquisition(wavelength_m, *, dust_k, environment_k, target_k,
                        unit_boundary, unit_target, clean_unit_target):
    """Black surrounding/target boundaries with a warm target contrast.

    The same closed target geometry is present in both hypotheses, at the
    environment temperature in the background and target_k when present.
    The cold-volume unit_boundary response includes unit emission from ALL
    black faces and the environment. unit_target and clean_unit_target
    isolate unit target emission with a dark environment. Uniform dust
    temperature is prescribed, not solved. No solar contribution.
    """
    import numpy as np
    if target_k<=environment_k:
        raise ValueError("This warm-contrast screen requires target above environment temperature")
    boundary,target,clean=(np.asarray(x,dtype=np.float64)
                           for x in (unit_boundary,unit_target,clean_unit_target))
    if boundary.shape!=target.shape or boundary.shape!=clean.shape:
        raise ValueError("Thermal transfer images must share a sensor grid")
    contrast=planck_contrast(wavelength_m,target_k,environment_k)
    background,clean_background,emitted=isothermal_cloud_acquisition(
        wavelength_m,dust_k=dust_k,environment_k=environment_k,unit_boundary=boundary)
    return background,contrast*target,contrast*clean,clean_background,emitted
