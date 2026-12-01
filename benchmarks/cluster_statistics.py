"""Finite-window coherent/diffuse diagnostic; not a bulk optical closure.

Identical isolated Mie spheres, a uniform rotation about the supplied common
origin and an equally weighted finite list of configurations. Orientations and
configurations are the specified ensemble, not an inferred equilibrium law.
"""
from math import pi
import numpy as np
from dustphysics.cluster_reference import rotational_average


def rotational_ensemble_moments(case, configurations_m, cosine, *, max_pairs):
    """Return differential cross sections (m²/sr) for this finite ensemble.

    E|A|² = |EA|² + E|A-EA|². The translation factor averaged over SO(3)
    is sinc(|q||r|). Positions must use a physically specified common origin;
    translating individual configurations changes their mean-field phase.
    This separates fluctuations of uncoupled amplitudes only, not coupled
    Maxwell fields or diffuse radiative transport in an infinite medium.
    max_pairs limits the total number of pair distances across configurations.
    """
    centers=np.asarray(configurations_m,dtype=np.float64)
    if centers.ndim!=3 or centers.shape[2]!=3 or min(centers.shape[:2])<1:
        raise ValueError("Require a nonempty ensemble of equal-size N x 3 configurations")
    replicates,count,_=centers.shape
    pairs=count*(count-1)//2
    if type(max_pairs) is not int or max_pairs<replicates*pairs:
        raise ValueError("Ensemble pair budget exceeded")
    mu=np.asarray(cosine,dtype=np.float64)
    total=None
    mean_factor=None
    for configuration in centers:
        incoherent,intensity=rotational_average(case,configuration,mu,max_pairs=pairs)
        q=(2*pi/case.wavelength_m)*np.sqrt(2*(1-mu))
        radii=np.linalg.norm(configuration,axis=1)
        if not np.all(np.isfinite(radii)):
            raise ValueError("Nonfinite distance from common rotation origin")
        factor=np.array([np.sum(np.sinc(k*radii/pi)) for k in q])
        if total is None:
            total=np.zeros_like(intensity)
            mean_factor=np.zeros_like(factor)
        total+=intensity/replicates
        mean_factor+=factor/replicates
    mean_field=(incoherent/count)*mean_factor**2
    diffuse=total-mean_field
    # Roundoff in sums and subtraction is not physical negative variance.
    allowance=64*np.finfo(float).eps*(replicates+count)*count*incoherent
    if (not np.all(np.isfinite(diffuse)) or np.any(diffuse < -allowance)):
        raise ArithmeticError("Finite-ensemble intensity violates variance nonnegativity")
    return incoherent,total,mean_field,np.maximum(diffuse,0)
