"""Independent-sphere Mueller scattering in the local scattering-plane basis.

The native miepython phase matrix supplies all polarization elements.
Mixtures are incoherent, weighted by scattering cross section rather than
number or mass. This is a scattering operator, not polarized ray transport:
rotation between scattering planes and propagation bases remains downstream.
"""
from dataclasses import dataclass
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
                return model.eradiate_config()
        previous = (mu,values)
        intervals *= 2
    raise ValueError("Mueller angular refinement exhausted without satisfying the supplied budget")
