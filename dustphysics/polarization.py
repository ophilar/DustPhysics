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
    import numpy as np
    import miepython
    if time_convention not in ("+","-"):
        raise ValueError("Explicit time convention must be '+' or '-'")
    mu = np.asarray(cosine,dtype=np.float64)
    if mu.ndim!=1 or mu.size<1 or not np.all(np.isfinite(mu)) or np.any(np.abs(mu)>1):
        raise ValueError("Require a nonempty finite one-dimensional cosine array in [-1,1]")
    weighted = scattering_components(parcels,sample)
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
    return MuellerMixture(sample.wavelength_m,mu,matrix,total,
                           fsum((w/total)*g for _,w,g in weighted),time_convention)
