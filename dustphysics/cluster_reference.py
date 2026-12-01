"""Uncoupled coherent reference for finite clusters of identical spheres.

Each sphere retains its isolated Mie response. Translation phases account
for interference; mutual excitation and recurrent scattering are excluded.
A rotational average is exact for this reference, not for coupled Maxwell
scattering. Positions are microscopic sphere centers, never CFD parcels.
"""
from math import isfinite,pi
from .scattering import SphereCase,mie_cross_sections

def _validated_geometry(radii_m, centers_m, max_pairs):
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
    radii=np.asarray(radii_m,dtype=np.float64)
    if radii.shape!=(n,) or np.any(~np.isfinite(radii)) or np.any(radii<=0):
        raise ValueError("Require one positive finite radius per sphere")
    distances=pdist(centers)
    i,j=np.triu_indices(n,1)
    if np.any(~np.isfinite(distances)) or np.any(distances<radii[i]+radii[j]):
        raise ValueError("Require non-overlapping spheres with finite separations")
    return centers,distances

def sphere_cases(constituent, count):
    """Resolve one homogeneous case or one explicit case per microscopic center."""
    cases=(constituent,)*count if isinstance(constituent,SphereCase) else tuple(constituent)
    if len(cases)!=count or not cases or len({c.wavelength_m for c in cases})!=1:
        raise ValueError("Require one sphere case per center at a common host wavelength")
    return cases

def _geometry(constituent, centers_m, max_pairs):
    cases=sphere_cases(constituent,len(centers_m))
    return _validated_geometry([c.radius_m for c in cases],centers_m,max_pairs)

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

def _wavevector_transfer(wavelength_m,mu,azimuth_rad):
    import numpy as np
    phi=np.broadcast_to(np.asarray(azimuth_rad,dtype=np.float64),mu.shape)
    if not np.all(np.isfinite(phi)):
        raise ValueError("Expected finite azimuths")
    transverse=np.sqrt(np.maximum(0,1-mu*mu))
    return (2*pi/wavelength_m)*np.column_stack(
        (-transverse*np.cos(phi),-transverse*np.sin(phi),1-mu))

def cluster_reference(constituent, centers_m, cosine, azimuth_rad, *, max_pairs):
    """Incoherent/coherent differential cross sections (m² sr⁻¹).

    Incident direction is +z. Azimuth is measured from +x. Angles are paired,
    or a scalar azimuth can be broadcast. No ensemble averaging.
    """
    import numpy as np
    centers,_=_geometry(constituent,centers_m,max_pairs)
    mu=_cosine(cosine)
    q=_wavevector_transfer(constituent.wavelength_m,mu,azimuth_rad)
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


def integrated_cluster_reference(constituent, centers_m, *, max_pairs,
                                 initial_order, max_order, relative_tolerance):
    """Refine Gauss-Legendre/polar and periodic azimuth quadrature together.

    Successive agreement is an empirical diagnostic, not a rigorous bound.
    The incoherent integral has an independent exact Mie cross-section
    reference, so its quadrature error must also meet the budget.
    """
    import numpy as np
    if (type(initial_order) is not int or type(max_order) is not int
            or initial_order<2 or max_order<2*initial_order
            or not isfinite(relative_tolerance) or not 0<relative_tolerance<1):
        raise ValueError("Require explicit quadrature refinement limits and tolerance")
    centers,_=_geometry(constituent,centers_m,max_pairs)
    cases=sphere_cases(constituent,len(centers))
    from math import fsum
    cross={c:mie_cross_sections(c)[0][2] for c in dict.fromkeys(cases)}
    exact=fsum(cross[c] for c in cases)
    if not isfinite(exact) or exact<=0:
        raise ValueError("Positive finite scattering required")
    prior=None
    history=[]
    order=initial_order
    while order<=max_order:
        z,w=np.polynomial.legendre.leggauss(order)
        phi=np.arange(2*order)*pi/order
        mu,az=np.meshgrid(z,phi,indexing="ij")
        inc,coh=polydisperse_reference(cases,centers,mu.ravel(),az.ravel(),
                                   max_pairs=max_pairs)
        integrate=lambda values:float(2*pi*np.sum(w*values.reshape(mu.shape).mean(axis=1)))
        incoherent,coherent=integrate(inc),integrate(coh)
        if not all(isfinite(v) and v>0 for v in (incoherent,coherent)):
            raise ArithmeticError("Invalid integrated scattering")
        inc_error=abs(incoherent/exact-1)
        successive=None if prior is None else abs(coherent-prior)/coherent
        history.append({"polar_order":order,"azimuth_count":2*order,
                        "incoherent_relative_error":inc_error,
                        "coherent_successive_relative_error":successive})
        if successive is not None and max(inc_error,successive)<=relative_tolerance:
            return {"incoherent_scattering_m2":exact,
                    "coherent_uncoupled_scattering_m2":coherent,
                    "quadrature_tolerance":relative_tolerance,
                    "quadrature_history":history}
        prior=coherent
        order*=2
    raise ArithmeticError(f"Cluster angular quadrature failed tolerance: {history}")


def polydisperse_reference(cases, centers_m, cosine, azimuth_rad, *, max_pairs,
                           orientation_average=False):
    """Uncoupled coherent differential cross sections for unequal spheres.

    One homogeneous lossless host, common host wavelength and explicit
    microscopic centers. The native Mie amplitudes use exp(-iωt), so translated
    fields acquire exp(+i(k_inc-k_out)·r). The two orthogonal incident states
    are averaged as intensities, never coherently combined. For a uniform SO(3)
    orientation average the phase factor of each pair becomes sinc(|q|r_ij).
    Mutual excitation, recurrent scattering and near fields remain excluded.
    """
    import numpy as np
    import miepython
    cases=tuple(cases)
    if not cases or len({case.wavelength_m for case in cases})!=1:
        raise ValueError("Require nonempty sphere cases at a common host wavelength")
    wavelength=cases[0].wavelength_m
    centers,distances=_validated_geometry([case.radius_m for case in cases],centers_m,max_pairs)
    mu=_cosine(cosine)
    if orientation_average:
        if azimuth_rad is not None:
            raise ValueError("Azimuth is not used by uniform orientation averaging")
    else:
        if azimuth_rad is None:
            raise ValueError("Fixed geometry requires explicit azimuth")
    # The equal-sphere factorization is algebraically identical and cheaper.
    if all(case==cases[0] for case in cases):
        if orientation_average:
            return rotational_average(cases[0],centers,mu,max_pairs=max_pairs)
        return cluster_reference(cases[0],centers,mu,azimuth_rad,max_pairs=max_pairs)
    # Normalization 'one' has unit integrated unpolarized intensity. Multiplying
    # the native complex amplitudes by sqrt(Csca) restores physical field units
    # while retaining their relative phases across different sphere types.
    unique={}
    with miepython.time_convention("-"):
        for case in dict.fromkeys(cases):
            cross,_=mie_cross_sections(case)
            if cross[2]==0:
                unique[case]=np.zeros((2,len(mu)),dtype=np.complex128)
            else:
                amplitudes=miepython.S1_S2(complex(case.n,-case.k),
                    2*pi*case.radius_m/wavelength,mu,norm="one")
                unique[case]=np.asarray(amplitudes)*np.sqrt(cross[2])
    amplitudes=np.stack([unique[case] for case in cases])
    if not np.all(np.isfinite(amplitudes)):
        raise ArithmeticError("Nonfinite native scattering amplitude")
    incoherent=.5*np.sum(np.abs(amplitudes)**2,axis=(0,1))
    coherent=np.empty_like(incoherent)
    if orientation_average:
        i,j=np.triu_indices(len(cases),1)
        q=(2*pi/wavelength)*np.sqrt(2*(1-mu))
        for angle,k in enumerate(q):
            a=amplitudes[:,:,angle]
            pair=np.real(np.sum(a[i]*np.conj(a[j]),axis=1))
            coherent[angle]=incoherent[angle]+np.sum(pair*np.sinc(k*distances/pi))
    else:
        q=_wavevector_transfer(wavelength,mu,azimuth_rad)
        centers=centers-centers[0]
        for angle,vector in enumerate(q):
            factors=np.exp(1j*(centers@vector))
            field=np.sum(amplitudes[:,:,angle]*factors[:,None],axis=0)
            coherent[angle]=.5*np.sum(np.abs(field)**2)
    allowance=64*np.finfo(float).eps*len(cases)*incoherent
    upper=len(cases)*incoherent
    if (not np.all(np.isfinite(coherent)) or np.any(coherent < -allowance)
            or np.any(coherent > upper+allowance)):
        raise ArithmeticError("Coherent intensity violates its finite-cluster bounds")
    return incoherent,np.clip(coherent,0,upper)
