"""Independent coherent two-sphere reference for collinear illumination.

The single-sphere amplitudes are unchanged by the other sphere. Their
translated far fields interfere, but this reference deliberately excludes
mutual excitation. It is not a self-consistent electromagnetic solution.
"""
from math import isfinite,pi
from .scattering import mie_cross_sections

def pair_reference(constituent, separation_m, cosine):
    """Return incoherent and coherent differential scattering cross sections.

    Both spheres have identical material/radius, and the separation vector is
    parallel to the incident wavevector. The scalar reference is unpolarized.
    Units: m² sr^-1. No orientation or ensemble averaging is implied.
    """
    import numpy as np
    import miepython
    if not isfinite(separation_m) or separation_m<2*constituent.radius_m:
        raise ValueError("Require non-overlapping identical spheres")
    mu=np.asarray(cosine,dtype=np.float64)
    if mu.ndim!=1 or mu.size<1 or not np.all(np.isfinite(mu)) or np.any(np.abs(mu)>1):
        raise ValueError("Expected finite scattering-angle cosines in [-1,1]")
    cross,_=mie_cross_sections(constituent)
    single=cross[2]*miepython.i_unpolarized(complex(constituent.n,-constituent.k),
           2*pi*constituent.radius_m/constituent.wavelength_m,mu,norm="one")
    # |1+exp(i*k*d*(1-mu))|² = 4*cos²(k*d*(1-mu)/2).
    coherent=4*np.cos(pi*separation_m/constituent.wavelength_m*(1-mu))**2*single
    return 2*single,coherent
