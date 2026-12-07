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
    The caller owns the selected native polarized variant.
    """
    import mitsuba as mi
    if mi.variant() not in ("scalar_spectral_polarized","scalar_mono_polarized","cuda_mono_polarized"):
        raise RuntimeError("Select a supported polarized Mitsuba variant explicitly")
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
    row=np.array([float(np.asarray(matrix[0,j]).item()) for j in range(4)],dtype=np.float64)
    result=np.einsum("...j,j->...",s,row)
    # Native scalar matrices use float32. Permit only bounded roundoff
    # at the passive intensity limits; reject a larger physical violation.
    budget=16*np.finfo(np.float32).eps*intensity
    if not np.all(np.isfinite(result)) or np.any(result < -budget) or np.any(result-intensity>budget):
        raise ArithmeticError("Native analyzer violates passive intensity bounds")
    return np.clip(result,0,intensity)


def ideal_dual_channel_detectability(background, target_present, *, angle_rad):
    """Equal-exposure ideal intensity vs polarization-resolved acquisition.

    Inputs are expected incident photon counts in a shared sensor Stokes
    basis, after propagation and common throughput. Complementary channels
    partition the same photons. Independent Poisson counts only; no detector
    noise, filter emission or propagation model is inferred. Squared mean
    separation with pooled Poisson variance is a proxy, not detection probability.
    """
    from math import pi
    off, on = (np.asarray(s, dtype=np.float64)
               for s in (background, target_present))
    if off.shape != on.shape:
        raise ValueError("Require matching background and target-present shapes")
    channels = tuple(np.stack([
        transmitted_intensity(s, parallel=1., perpendicular=0., angle_rad=angle_rad),
        transmitted_intensity(s, parallel=1., perpendicular=0., angle_rad=angle_rad + pi/2)
    ], axis=-1) for s in (off, on))

    def separation(a, b):
        variance = a/2 + b/2
        standardized = np.divide(b-a, np.sqrt(variance),
                                 out=np.zeros_like(variance), where=variance>0)
        return standardized**2

    return {
        "background_channels": channels[0],
        "target_present_channels": channels[1],
        "intensity_separation_squared": separation(off[...,0], on[...,0]),
        "polarized_separation_squared": np.sum(separation(*channels), axis=-1),
    }


def linear_rejection(stokes, *, parallel, perpendicular, angle_rad):
    """Radiance rejection at one wavelength and fixed sensor orientation.

    Input is propagated Stokes radiance in a common sensor basis. Apply
    separately to physically tagged dust-scattered, dust-emitted and
    scene-originating components. Dark pixels have undefined fractional
    rejection and DoLP, represented by NaN with an explicit valid mask.
    The ideal orientation envelope is not a globally attainable filter
    setting for a spatially varying polarization field.
    """
    s = np.asarray(stokes, dtype=np.float64)
    transmitted = transmitted_intensity(s, parallel=parallel,
                                        perpendicular=perpendicular,
                                        angle_rad=angle_rad)
    intensity = s[...,0]
    valid = intensity > 0
    def fraction(numerator):
        return np.divide(numerator, intensity, out=np.full_like(intensity,np.nan),
                         where=valid)
    dolp = fraction(np.hypot(s[...,1],s[...,2]))
    return {"incident_radiance": intensity,
            "transmitted_radiance": transmitted,
            "rejected_radiance": intensity-transmitted,
            "rejected_fraction": fraction(intensity-transmitted),
            "linear_polarization_fraction": dolp,
            "ideal_max_rejected_fraction": (1+dolp)/2,
            "valid": valid}
