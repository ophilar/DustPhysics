"""Certified thermal scalar calculations; native Stokes transport stays binary64."""
from fractions import Fraction
from math import isfinite
from flint import arb
from fluxcommon_certified_arithmetic import ball,adaptive_enclosure
from .thermal import planck_contrast_factor

# Exact SI defining constants, reduced once outside the refinement loop.
H=Fraction('6.62607015e-34')
C=299792458
K=Fraction('1.380649e-23')
C1=2*H*C*C
C2=H*C/K


def planck_enclosure(wavelength_m,temperature_k,*,target_bits,max_bits,initial_bits,reference_k=None):
    """Return working bits and radiance (or signed contrast) enclosure.

    SI defining constants are exact decimals. Reference temperature, when
    supplied, requests B(temperature)-B(reference), not two rounded values.
    """
    temperatures=(temperature_k,) if reference_k is None else (temperature_k,reference_k)
    if not all(isfinite(v) and v>0 for v in (wavelength_m,*temperatures)):
        raise ValueError("Require positive finite wavelength and temperatures")
    hot_value=max(temperatures)
    cold_value=min(temperatures)
    gap=Fraction(hot_value)-Fraction(cold_value) if reference_k is not None else None
    def evaluate():
        if gap==0:
            return (arb(0),)
        w=ball(wavelength_m)
        hot=ball(hot_value)
        scale=ball(C2)/w
        x_hot=scale/hot
        radiance=ball(C1)/(w**5*x_hot.expm1())
        if gap is None:
            return (radiance,)
        cold=ball(cold_value)
        x_cold=scale/cold
        delta=x_hot*ball(gap)/cold
        contrast=radiance*planck_contrast_factor(x_hot,delta,x_cold,arb.expm1)
        return (contrast if temperature_k>reference_k else -contrast,)
    return adaptive_enclosure(evaluate,target_bits=target_bits,max_bits=max_bits,initial_bits=initial_bits)
