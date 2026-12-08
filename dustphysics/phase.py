"""Adaptive, scalar unpolarized phase tables for homogeneous sphere mixtures.

Upstream miepython computes the angular intensity; Mitsuba handles sampling.
The table is a volume-averaged mixture, not valid as a common spatial phase
unless the scattering-weighted size distribution is spatially invariant.
The refinement diagnostics are empirical, not certified interpolation bounds.
"""
from dataclasses import dataclass
from math import fsum, isfinite, pi
from .scattering import SphereCase, mie_cross_sections
from .coupling import diameter_counts

@dataclass(frozen=True)
class PhaseTable:
    wavelength_m: float
    values: tuple[float, ...]   # per steradian, mu = -1 ... +1
    normalization_error: float
    asymmetry_error: float
    refinement_l1: float
    reference_asymmetry: float

    def mitsuba_config(self):
        return {"type":"tabphase","values":",".join(format(v,".17g") for v in self.values)}

def scattering_components(parcels, sample):
    """Exact-size mixture components weighted by total scattering cross section."""
    return scattering_components_from_counts(diameter_counts(parcels),sample)


def scattering_components_from_counts(counts,sample,*,solve=mie_cross_sections):
    """Same phase weights for spatial parcels and explicit size populations."""
    weighted=[]
    for diameter,count in counts.items():
        if not isfinite(count) or count<0:
            raise ValueError("Invalid scattering population")
        if not count:
            continue
        case = SphereCase(diameter/2,sample.wavelength_m,sample.n,sample.k)
        cross,g=solve(case)
        weight = count*cross[2]
        if not isfinite(weight) or weight < 0:
            raise ValueError("Invalid scattering weight")
        if weight:
            weighted.append((case,weight,g))
    return weighted

def mixture_phase(parcels, sample, initial_intervals, max_intervals, tolerance):
    return phase_from_weights(sample.wavelength_m, scattering_components(parcels,sample),
                              initial_intervals,max_intervals,tolerance)

def phase_from_weights(wavelength_m, weighted, initial_intervals, max_intervals, tolerance):
    """Refine normalized phase from existing sphere/cross-section/moment data."""
    import numpy as np
    import miepython
    if type(initial_intervals) is not int or type(max_intervals) is not int or initial_intervals < 2 or max_intervals < 2*initial_intervals:
        raise ValueError("Require at least two nested angular resolutions")
    if not isfinite(tolerance) or not 0 < tolerance < 1:
        raise ValueError("Require an explicit angular error tolerance in (0,1)")
    weighted = tuple(weighted)
    for case,weight,g in weighted:
        if case.wavelength_m != wavelength_m or not isfinite(weight) or weight <= 0:
            raise ValueError("Invalid weighted phase component")
        if not isfinite(g) or not -1 <= g <= 1:
            raise ValueError("Invalid upstream asymmetry")
    total = fsum(w for _,w,_ in weighted)
    if not isfinite(total) or total <= 0:
        raise ValueError("A phase function requires positive total scattering")
    reference_g = fsum((w/total)*g for _,w,g in weighted)
    previous = None
    intervals = initial_intervals
    while intervals <= max_intervals:
        mu = np.linspace(-1,1,intervals+1)
        values = np.zeros_like(mu)
        for case,weight,_ in weighted:
            values += (weight/total)*miepython.i_unpolarized(
                complex(case.n,-case.k),2*pi*case.radius_m/case.wavelength_m,mu,norm="one")
        if not np.all(np.isfinite(values)) or np.any(values < 0):
            raise ValueError("Invalid upstream phase values")
        integral = float(2*pi*np.trapezoid(values,mu))
        if not isfinite(integral) or integral <= 0:
            raise ValueError("Invalid phase table integral")
        error = abs(integral-1)
        values /= integral
        # Exact first moment of the piecewise-linear table on each interval.
        moment = float(2*pi*np.sum((mu[1:]-mu[:-1])*
                   ((2*mu[:-1]+mu[1:])*values[:-1]+(mu[:-1]+2*mu[1:])*values[1:])/6))
        g_error = abs(moment-reference_g)
        if previous is not None:
            coarse = np.interp(mu,*previous)
            # Conservative upper bound for L1 difference of the two linear tables.
            l1 = float(2*pi*np.trapezoid(np.abs(values-coarse),mu))
            if max(error,g_error,l1) <= tolerance:
                return PhaseTable(wavelength_m,tuple(map(float,values)),
                                  error,g_error,l1,reference_g)
        previous = (mu,values)
        intervals *= 2
    raise ValueError("Angular refinement exhausted without satisfying the supplied budget")
