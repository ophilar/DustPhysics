"""Explicit Arb collision evaluation with bounded adaptive working precision.

Uses the same particle formulas as binary64 screening. Inputs are exact
represented numbers (including Fraction for exact decimal data); empirical
coefficients are treated as their stated nominal decimals. Arithmetic only,
not a certificate of the physical model. Use in a dedicated serial process:
python-flint's precision context is global.
"""
from math import isfinite

from flint import arb
from fluxcommon_certified_arithmetic import ball,adaptive_enclosure

from .particles import (BOLTZMANN_DECIMAL, slip_correction, diffusion_value,
                        settling_value, brownian_value, differential_settling_value)


def collision_enclosure(first,second,gas,gravity,*,target_bits,max_bits,initial_bits):
    """Return (working bits, Brownian ball, settling ball), in SI.

    A known zero settling kernel is exact; all other values must achieve
    the supplied relative accuracy. Exhaustion raises explicitly.
    """
    if not isfinite(gravity) or gravity<0:
        raise ValueError("Gravity magnitude must be finite and nonnegative")
    zero_settling=(gravity==0 or first==second or
                   first.density==second.density==gas.density)
    def evaluate():
        d1,d2,rho1,rho2,T,mu,rho_g,ell,g=map(ball,(
            first.diameter,second.diameter,first.density,second.density,
            gas.temperature,gas.viscosity,gas.density,gas.mean_free_path,gravity))
        circle=arb.pi()
        kb=arb(BOLTZMANN_DECIMAL)
        radius=(d1+d2)/2
        c1=slip_correction(d1,ell,arb,arb.exp)
        c2=slip_correction(d2,ell,arb,arb.exp)
        D1=diffusion_value(d1,T,mu,c1,circle,kb)
        D2=diffusion_value(d2,T,mu,c2,circle,kb)
        brownian=brownian_value(radius,D1,D2,circle)
        if zero_settling:
            settling=arb(0)
        else:
            v1=settling_value(d1,rho1,rho_g,mu,g,c1)
            v2=settling_value(d2,rho2,rho_g,mu,g,c2)
            settling=differential_settling_value(radius,v1,v2,circle)
        return brownian,settling
    return adaptive_enclosure(evaluate,target_bits=target_bits,max_bits=max_bits,initial_bits=initial_bits)
