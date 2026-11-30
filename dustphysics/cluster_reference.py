"""Uncoupled coherent reference for finite clusters of identical spheres.

Each sphere retains its isolated Mie response. Translation phases account
for interference; mutual excitation and recurrent scattering are excluded.
A rotational average is exact for this reference, not for coupled Maxwell
scattering. Positions are microscopic sphere centers, never CFD parcels.
"""
from math import isfinite,pi
from .scattering import mie_cross_sections

def _geometry(constituent, centers_m, max_pairs):
    import numpy as np
    from scipy.spatial.distance import pdist
    centers=np.asarray(centers_m,dtype=np.float64)
    if centers.ndim!=2 or centers.shape[1]!=3 or len(centers)<1 or not np.all(np.isfinite(centers)):
        raise ValueError("Require finite nonempty N x 3 sphere centers")
    if type(max_pairs) is not int or max_pairs<0:
        raise ValueError("Require explicit nonnegative pair budget")
    n=len(centers)
    if n*(n-1)//2>max_pairs:
        raise ValueError("Cluster pair budget exceeded")
    distances=pdist(centers)
    if np.any(~np.isfinite(distances)) or np.any(distances<2*constituent.radius_m):
        raise ValueError("Require non-overlapping spheres with finite separations")
    return centers,distances

def _cosine(cosine):
    import numpy as np
    mu=np.asarray(cosine,dtype=np.float64)
    if mu.ndim!=1 or len(mu)<1 or not np.all(np.isfinite(mu)) or np.any(np.abs(mu)>1):
        raise ValueError("Expected finite scattering-angle cosines in [-1,1]")
    return mu

def _single(constituent,mu):
    import miepython
    cross,_=mie_cross_sections(constituent)
    return cross[2]*miepython.i_unpolarized(complex(constituent.n,-constituent.k),
        2*pi*constituent.radius_m/constituent.wavelength_m,mu,norm="one")

def cluster_reference(constituent, centers_m, cosine, azimuth_rad, *, max_pairs):
    """Incoherent/coherent differential cross sections (m² sr⁻¹).

    Incident direction is +z. Azimuth is measured from +x. Angles are paired,
    or a scalar azimuth can be broadcast. No ensemble averaging.
    """
    import numpy as np
    centers,_=_geometry(constituent,centers_m,max_pairs)
    mu=_cosine(cosine)
    phi=np.broadcast_to(np.asarray(azimuth_rad,dtype=np.float64),mu.shape)
    if not np.all(np.isfinite(phi)):
        raise ValueError("Expected finite azimuths")
    transverse=np.sqrt(np.maximum(0,1-mu*mu))
    q=(2*pi/constituent.wavelength_m)*np.column_stack(
        (-transverse*np.cos(phi),-transverse*np.sin(phi),1-mu))
    # Center relative to the first sphere so global translations do not
    # contribute a numerically large irrelevant phase.
    centers=centers-centers[0]
    factors=np.empty(len(mu),dtype=np.float64)
    for i,vector in enumerate(q):
        factors[i]=abs(np.sum(np.exp(1j*(centers@vector))))**2
    single=_single(constituent,mu)
    return len(centers)*single,factors*single

def rotational_average(constituent, centers_m, cosine, *, max_pairs):
    """Average uncoupled scattering over uniform SO(3) cluster orientations.

    The Debye structure factor is N+2Σ sinc(|q|r_ij), with sinc(x)=sin(x)/x.
    Each angle is processed independently to avoid an angles-by-pairs array.
    """
    import numpy as np
    centers,distances=_geometry(constituent,centers_m,max_pairs)
    mu=_cosine(cosine)
    q=(2*pi/constituent.wavelength_m)*np.sqrt(2*(1-mu))
    n=len(centers)
    factors=np.array([n+2*np.sum(np.sinc(k*distances/pi)) for k in q])
    # A negative value beyond floating-point cancellation is nonphysical.
    roundoff=32*np.finfo(np.float64).eps*n*n
    if np.any(factors < -roundoff) or np.any(factors > n*n+roundoff):
        raise ArithmeticError("Unphysical rotationally averaged structure factor")
    single=_single(constituent,mu)
    return n*single,np.clip(factors,0,n*n)*single
