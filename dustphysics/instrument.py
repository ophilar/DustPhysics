"""Native instrument linear-diattenuator interface at one physical wavelength.

Stokes inputs must already use a common sensor transverse reference basis,
viewed from the sensor toward the light source. Angles are counterclockwise
from its positive-Q axis, in radians. Transmissions are intensity fractions.
This is a passive, nonemitting optical element, not a medium or camera model.
"""
from math import isfinite
import numpy as np


def transmitted_intensity(stokes, *, parallel, perpendicular, angle_rad):
    """Apply Mitsuba's native rotated diattenuator to Stokes arrays (...,4).

    Only the intensity channel is returned. For a nonideal LWIR element,
    add independently specified self-emission/reflection and detector
    response downstream; transmission alone does not determine emissivity.
    The caller owns the selected Mitsuba scalar polarized variant.
    """
    import mitsuba as mi
    if mi.variant() != "scalar_spectral_polarized":
        raise RuntimeError("Select scalar_spectral_polarized explicitly")
    if not all(isfinite(x) and 0<=x<=1 for x in (parallel,perpendicular)):
        raise ValueError("Require finite intensity transmissions in [0,1]")
    if not isfinite(angle_rad):
        raise ValueError("Require finite analyzer angle")
    s=np.asarray(stokes,dtype=np.float64)
    if s.ndim<1 or s.shape[-1]!=4 or not np.all(np.isfinite(s)):
        raise ValueError("Require finite Stokes arrays (...,4)")
    intensity=s[...,0]
    degree=np.hypot.reduce(s[...,1:],axis=-1)
    if np.any(intensity<0) or np.any(degree>intensity+8*np.finfo(float).eps*intensity):
        raise ValueError("Nonphysical Stokes vector")
    # Reduce the periodic angle before calling the native float32 interface.
    from math import remainder, pi
    matrix=mi.mueller.rotated_element(remainder(angle_rad,pi),
                                      mi.mueller.diattenuator(parallel,perpendicular))
    row=np.array([float(matrix[0,j]) for j in range(4)],dtype=np.float64)
    result=np.einsum("...j,j->...",s,row)
    # Native scalar matrices use float32. Permit only bounded roundoff
    # at the passive intensity limits; reject a larger physical violation.
    budget=16*np.finfo(np.float32).eps*intensity
    if not np.all(np.isfinite(result)) or np.any(result < -budget) or np.any(result-intensity>budget):
        raise ArithmeticError("Native analyzer violates passive intensity bounds")
    return np.clip(result,0,intensity)
