"""Homogeneous statistical cloud diagnostics, independent of parcel count.

A population is represented by exact supplied diameter classes and expected
number densities, not by individual coordinates. No pair correlation or
dependent-scattering closure is inferred from these moments.
"""
from dataclasses import dataclass
from math import exp,fsum,isfinite,isclose,pi
from .particles import Sphere
from .coupling import bulk_optics_from_counts

def number_densities_from_mass_fractions(mass_concentration_kg_m3, density_kg_m3, fractions):
    """Convert explicitly discrete mass fractions to number densities (m^-3).

    One material density; fractions map diameter (m) to mass fraction.
    Do not interpret these as a continuous PDF or as number fractions.
    """
    if not isfinite(mass_concentration_kg_m3) or mass_concentration_kg_m3<0:
        raise ValueError("Require nonnegative finite mass concentration")
    if not isfinite(density_kg_m3) or density_kg_m3<=0:
        raise ValueError("Require positive finite material density")
    if not fractions or any(not isfinite(f) or f<0 for f in fractions.values()):
        raise ValueError("Require nonnegative mass fractions")
    if not isclose(fsum(fractions.values()),1.,rel_tol=0.,abs_tol=1e-12):
        raise ValueError("Mass fractions must sum to one")
    result={}
    for diameter,fraction in fractions.items():
        mass=Sphere(diameter,density_kg_m3).mass
        if not isfinite(mass) or mass<=0:
            raise ValueError("Sphere mass outside representable range")
        number=mass_concentration_kg_m3*fraction/mass
        if not isfinite(number):
            raise ValueError("Number density outside representable range")
        result[diameter]=number
    return result

@dataclass(frozen=True)
class CloudMoments:
    number_density_m3: float
    physical_particle_count: float
    mass_concentration_kg_m3: float
    total_mass_kg: float
    solid_volume_fraction: float
    characteristic_spacing_m: float | None
    representative_volume_m3: float

def cloud_moments(number_densities, density_kg_m3, volume_m3):
    """Characteristic spacing n^(-1/3), not a measured nearest-neighbor distance."""
    if not all(isfinite(v) and v>0 for v in (density_kg_m3,volume_m3)):
        raise ValueError("Require positive finite density and volume")
    masses=[]
    for diameter,number in number_densities.items():
        if not isfinite(number) or number<0:
            raise ValueError("Invalid number density")
        mass=Sphere(diameter,density_kg_m3).mass
        if not isfinite(mass) or mass<=0:
            raise ValueError("Invalid sphere mass")
        masses.append(number*mass)
    n=fsum(number_densities.values())
    concentration=fsum(masses)
    solid=concentration/density_kg_m3
    if not 0<=solid<=1 or not all(isfinite(v) for v in (n,n*volume_m3,concentration*volume_m3)):
        raise ValueError("Cloud moments outside physical or representable bounds")
    return CloudMoments(n,n*volume_m3,concentration,concentration*volume_m3,solid,
                        n**(-1/3) if n else None,volume_m3)

def homogeneous_optics(number_densities,spectrum,path_length_m):
    """Independent-particle coefficients and direct (uncollided) transmittance.

    Use a unit representative volume for number densities, so runtime is
    independent of physical cloud volume and physical particle count.
    Direct transmission is not total diffuse transmission or an image.
    """
    if not isfinite(path_length_m) or path_length_m<0:
        raise ValueError("Require nonnegative finite optical path")
    coefficients=bulk_optics_from_counts(number_densities,1.,spectrum)
    rows=[]
    for c in coefficients:
        tau=c.extinction_m_inv*path_length_m
        if not isfinite(tau) or tau<0:
            raise ValueError("Optical depth outside representable range")
        rows.append({"wavelength_m":c.wavelength_m,
                     "extinction_m_inv":c.extinction_m_inv,
                     "absorption_m_inv":c.absorption_m_inv,
                     "scattering_m_inv":c.scattering_m_inv,
                     "optical_depth":tau,"direct_transmittance":exp(-tau),
                     "extinction_mean_free_path_m":1/c.extinction_m_inv if c.extinction_m_inv else None})
    return tuple(rows)
