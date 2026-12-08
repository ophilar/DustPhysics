"""Independent-sphere Mueller scattering in the local scattering-plane basis.

The native miepython phase matrix supplies all polarization elements.
Mixtures are incoherent, weighted by scattering cross section rather than
number or mass. This is a scattering operator, not polarized ray transport:
rotation between scattering planes and propagation bases remains downstream.
"""
from dataclasses import dataclass, replace
from math import fsum,isfinite,pi
from .phase import scattering_components

@dataclass(frozen=True)
class MuellerMixture:
    wavelength_m: float
    cosine: object
    phase_matrix_sr_inv: object
    total_scattering_cross_section_m2: float
    asymmetry: float
    time_convention: str

    def eradiate_config(self):
        """Native spherical Mueller table; explicit cosine and all six entries."""
        import numpy as np
        if self.cosine[0]!=-1 or self.cosine[-1]!=1 or not np.all(np.diff(self.cosine)>0):
            raise ValueError("Native phase table requires an increasing complete cosine grid")
        def csv(values):
            return ",".join(format(v,".17g") for v in values)
        config = {"type":"tabphase_polarized","nodes":csv(self.cosine)}
        for i,j in ((0,0),(0,1),(1,1),(2,2),(2,3),(3,3)):
            config[f"m{i+1}{j+1}"] = csv(self.phase_matrix_sr_inv[i,j])
        return config

    def differential_coefficient(self, volume_m3):
        """Differential scattering matrix in m^-1 sr^-1."""
        if not isfinite(volume_m3) or volume_m3<=0:
            raise ValueError("Require a finite positive representative volume")
        return self.phase_matrix_sr_inv*(self.total_scattering_cross_section_m2/volume_m3)

def mueller_mixture(parcels, sample, cosine, *, time_convention):
    """Evaluate a normalized Mueller phase matrix on explicitly supplied angles.

    Time convention must be "+" (exp(+iωt), Wiscombe) or "-" (exp(-iωt),
    Bohren–Huffman); circular-polarization off-diagonal signs depend on it.
    Array axes are (Stokes output, Stokes input, scattering angle).
    """
    return mueller_from_weights(sample.wavelength_m,scattering_components(parcels,sample),
                                cosine,time_convention=time_convention)


def mueller_from_weights(wavelength_m, weighted, cosine, *, time_convention):
    """Shared upstream angular evaluation using existing cross-section weights."""
    import numpy as np
    import miepython
    weighted = tuple(weighted)
    if any(case.wavelength_m!=wavelength_m or not isfinite(w) or w<=0
           for case,w,_ in weighted):
        raise ValueError("Invalid weighted Mueller component")
    if time_convention not in ("+","-"):
        raise ValueError("Explicit time convention must be '+' or '-'")
    mu = np.asarray(cosine,dtype=np.float64)
    if mu.ndim!=1 or mu.size<1 or not np.all(np.isfinite(mu)) or np.any(np.abs(mu)>1):
        raise ValueError("Require a nonempty finite one-dimensional cosine array in [-1,1]")
    total = fsum(w for _,w,_ in weighted)
    if not isfinite(total) or total<=0:
        raise ValueError("A normalized Mueller mixture requires positive total scattering")
    matrix = np.zeros((4,4,len(mu)),dtype=np.float64)
    with miepython.time_convention(time_convention):
        for case,weight,g in weighted:
            if not isfinite(g) or not -1<=g<=1:
                raise ValueError("Invalid upstream asymmetry")
            values = np.asarray(miepython.phase_matrix(complex(case.n,-case.k),
                        2*pi*case.radius_m/case.wavelength_m,mu,norm="one"))
            values = values.reshape(4,4,len(mu))
            if not np.all(np.isfinite(values)):
                raise ValueError("Nonfinite upstream Mueller matrix")
            matrix += (weight/total)*values
    mu = mu.copy()
    mu.setflags(write=False)
    matrix.setflags(write=False)
    return MuellerMixture(wavelength_m,mu,matrix,total,
                           fsum((w/total)*g for _,w,g in weighted),time_convention)


def refined_mueller_config(wavelength_m, weighted, initial_intervals, max_intervals,
                           tolerance, *, time_convention):
    """Converge all matrix entries, scalar integral and exact interpolant moment.

    Errors are empirical successive-grid comparisons, not certified bounds.
    The native plugin normalizes all entries by the same M11 integral.
    """
    import numpy as np
    if (type(initial_intervals) is not int or type(max_intervals) is not int or
            initial_intervals<2 or max_intervals<2*initial_intervals or
            not isfinite(tolerance) or not 0<tolerance<1):
        raise ValueError("Require valid nested phase resolutions and tolerance")
    weighted = tuple(weighted)
    previous = None
    intervals = initial_intervals
    while intervals<=max_intervals:
        mu = np.linspace(-1,1,intervals+1)
        model = mueller_from_weights(wavelength_m,weighted,mu,
                                     time_convention=time_convention)
        matrix = model.phase_matrix_sr_inv
        intensity = matrix[0,0]
        integral = float(2*pi*np.trapezoid(intensity,mu))
        if integral<=0:
            raise ArithmeticError("Nonpositive Mueller normalization")
        values = matrix/integral
        y = values[0,0]
        moment = float(2*pi*np.sum(np.diff(mu)*
                       ((2*mu[:-1]+mu[1:])*y[:-1]+(mu[:-1]+2*mu[1:])*y[1:])/6))
        if previous is not None:
            coarse = np.apply_along_axis(lambda row:np.interp(mu,previous[0],row),
                                         -1,previous[1])
            l1 = float(np.max(2*pi*np.trapezoid(np.abs(values-coarse),mu,axis=-1)))
            if max(abs(integral-1),abs(moment-model.asymmetry),l1)<=tolerance:
                values.setflags(write=False)
                return replace(model,phase_matrix_sr_inv=values).eradiate_config()
        previous = (mu,values)
        intervals *= 2
    raise ValueError("Mueller angular refinement exhausted without satisfying the supplied budget")


def _adaptive_mueller_model(wavelength_m, weighted, initial_intervals, max_intervals,
                            tolerance, *, time_convention):
    """Refine local angular intervals using the full Mueller interpolation error.

    Start on a uniform scattering-angle grid (dense in cosine at both poles).
    Evaluate true midpoint matrices, reuse previously evaluated nodes, and
    bisect the intervals contributing most to the estimated integrated error.
    This is an empirical quadrature estimator, not a certified error bound.
    """
    import numpy as np
    from math import ceil
    if (type(initial_intervals) is not int or type(max_intervals) is not int or
            initial_intervals < 2 or max_intervals < 2*initial_intervals or
            not isfinite(tolerance) or not 0 < tolerance < 1):
        raise ValueError("Require valid phase resolutions and tolerance")
    weighted = tuple(weighted)
    if not weighted:
        raise ValueError("Require nonempty weighted components")
    # Resolve the angular oscillation scale of the largest sphere before
    # midpoint error estimation; retain the existing explicit node budget.
    size = max(2*pi*c.radius_m/wavelength_m for c,_,_ in weighted)
    intervals = max(initial_intervals, ceil(4*size))
    if intervals > max_intervals:
        raise ValueError("Initial angular resolution exceeds phase budget")
    nodes = -np.cos(np.linspace(0.,pi,intervals+1))
    nodes[[0,-1]] = [-1.,1.]
    cache = {}
    reference = mueller_from_weights(wavelength_m,weighted,nodes,
                                      time_convention=time_convention)
    cache.update(zip(nodes,np.moveaxis(reference.phase_matrix_sr_inv,-1,0)))

    def evaluate(x):
        missing = [v for v in x if v not in cache]
        if missing:
            model = mueller_from_weights(wavelength_m,weighted,missing,
                                         time_convention=time_convention)
            cache.update(zip(missing,np.moveaxis(model.phase_matrix_sr_inv,-1,0)))
        return np.stack([cache[v] for v in x],axis=-1)

    while len(nodes)-1 <= max_intervals:
        values = evaluate(nodes)
        width = np.diff(nodes)
        mid = nodes[:-1]+width/2
        midpoint = evaluate(mid)
        integral = float(2*pi*np.trapezoid(values[0,0],nodes))
        if integral <= 0:
            raise ArithmeticError("Nonpositive Mueller normalization")
        y = values[0,0]/integral
        moment = float(2*pi*np.sum(width*((2*nodes[:-1]+nodes[1:])*y[:-1]
                       +(nodes[:-1]+2*nodes[1:])*y[1:])/6))
        # Integral of the absolute difference of the two linear interpolants
        # on each interval is exactly half its width times midpoint residual.
        local = pi*width*np.max(np.abs(midpoint-(values[...,:-1]+values[...,1:])/2),
                                axis=(0,1))
        estimate = float(local.sum()/integral)
        if max(abs(integral-1),abs(moment-reference.asymmetry),estimate) <= tolerance/2:
            nodes.setflags(write=False)
            values=values/integral
            values.setflags(write=False)
            return MuellerMixture(wavelength_m,nodes,values,
                reference.total_scattering_cross_section_m2,reference.asymmetry,time_convention)
        available = max_intervals-(len(nodes)-1)
        if available <= 0 or not np.any(local>0):
            break
        # Refine the intervals accounting for 80% of the estimated error.
        # Reuse their already evaluated midpoint matrices in the next round.
        order = np.argsort(-local,kind="stable")
        count = int(np.searchsorted(np.cumsum(local[order]),.8*local.sum()))+1
        chosen = order[:min(count,available)]
        nodes = np.sort(np.concatenate((nodes,mid[chosen])))
    raise ValueError("Adaptive Mueller refinement exhausted the supplied budget")


def adaptive_mueller_config(wavelength_m, weighted, initial_intervals, max_intervals,
                            tolerance, *, time_convention):
    """Opt-in irregular native Mueller table; same physical scattering model."""
    return _adaptive_mueller_model(wavelength_m,weighted,initial_intervals,
        max_intervals,tolerance,time_convention=time_convention).eradiate_config()
