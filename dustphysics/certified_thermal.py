"""Certified thermal scalar calculations; native Stokes transport stays binary64."""
from math import isfinite
from flint import arb
from fluxcommon_certified_arithmetic import ball,adaptive_enclosure
from .thermal import planck_contrast_factor


def planck_enclosure(wavelength_m,temperature_k,*,target_bits,max_bits,initial_bits,reference_k=None):
    """Return working bits and radiance (or signed contrast) enclosure.

    SI defining constants are exact decimals. Reference temperature, when
    supplied, requests B(temperature)-B(reference), not two rounded values.
    """
    temperatures=(temperature_k,) if reference_k is None else (temperature_k,reference_k)
    if not all(isfinite(v) and v>0 for v in (wavelength_m,*temperatures)):
        raise ValueError("Require positive finite wavelength and temperatures")
    def evaluate():
        w=ball(wavelength_m)
        hot=ball(max(temperatures))
        h,c,k=arb("6.62607015e-34"),arb(299792458),arb("1.380649e-23")
        x_hot=h*c/(k*w*hot)
        radiance=2*h*c*c/(w**5*x_hot.expm1())
        if reference_k is None:
            return (radiance,)
        if temperature_k==reference_k:
            return (arb(0),)
        cold=ball(min(temperatures))
        x_cold=h*c/(k*w*cold)
        # Difference in exact represented temperatures, prior to Arb conversion.
        from fractions import Fraction
        gap=ball(abs(Fraction(temperature_k)-Fraction(reference_k)))
        delta=x_hot*gap/cold
        contrast=radiance*planck_contrast_factor(x_hot,delta,x_cold,arb.expm1)
        return (contrast if temperature_k>reference_k else -contrast,)
    return adaptive_enclosure(evaluate,target_bits=target_bits,max_bits=max_bits,initial_bits=initial_bits)
