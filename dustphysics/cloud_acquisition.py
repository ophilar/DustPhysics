"""Dust-cloud acquisition observables, not a target detector or transport solver."""
from math import radians, degrees, atan2, hypot
import numpy as np

from .instrument import transmitted_intensity


def cloud_maps(observed, clean, angles_deg):
    """Map absolute Stokes, signed cloud contrast and ideal analyzer effects.

    Selective contrast change is 2*(I_analyzed - I_clean_analyzed) - (I-I_clean),
    removing ordinary 50% attenuation. Signed contrast is not a Stokes vector.
    AoLP is undefined where linear polarization vanishes. Circular channels
    follow the supplied Stokes V convention, without a hardware retarder model.
    """
    s,b=(np.asarray(x,dtype=float) for x in (observed,clean))
    if s.shape!=b.shape or s.ndim!=3 or s.shape[-1]!=4:
        raise ValueError("Require matching HxWx4 Stokes images")
    intensity=s[...,0]
    linear=np.hypot(s[...,1],s[...,2])
    contrast=intensity-b[...,0]
    dolp=np.divide(linear,intensity,out=np.full_like(intensity,np.nan),where=intensity>0)
    aolp=np.where(linear>0,.5*np.arctan2(s[...,2],s[...,1]),np.nan)
    maps={"intensity":intensity,"contrast":contrast,"dolp":dolp,"aolp_rad":aolp,
          "circular_plus":(intensity+s[...,3])/2,"circular_minus":(intensity-s[...,3])/2}
    total=float(intensity.sum())
    abs_contrast=float(np.abs(contrast).sum())
    q_sum,u_sum=(float(s[...,j].sum()) for j in (1,2))
    net_linear=hypot(q_sum,u_sum)
    metrics={"mean_intensity":float(intensity.mean()),
             "mean_signed_cloud_contrast":float(contrast.mean()),
             "mean_absolute_cloud_contrast":float(np.abs(contrast).mean()),
             "intensity_weighted_dolp":float(linear.sum())/total if total>0 else None,
             "intensity_weighted_abs_docp":float(np.abs(s[...,3]).sum())/total if total>0 else None,
             "unfiltered_radiance_sum":total,
             "ideal_unpolarized_rejection_percent":50.,
             "ideal_global_max_rejection_percent":50*(1+net_linear/total) if total>0 else None,
             "ideal_global_rejecting_angle_deg":(degrees(atan2(u_sum,q_sum))/2+90)%180 if net_linear>0 else None,
             "ideal_pixelwise_max_rejection_percent":50*(1+float(linear.sum())/total) if total>0 else None,
             "analyzers":[]}
    for angle in angles_deg:
        p=transmitted_intensity(s,parallel=1.,perpendicular=0.,angle_rad=radians(angle))
        pb=transmitted_intensity(b,parallel=1.,perpendicular=0.,angle_rad=radians(angle))
        delta=p-pb
        selective=2*delta-contrast
        maps[f"linear_{angle:g}"]=p
        maps[f"linear_{angle:g}_contrast"]=delta
        maps[f"linear_{angle:g}_selective_contrast"]=selective
        filtered=float(p.sum())
        retained=filtered/total if total>0 else None
        rejection=100*(1-retained) if retained is not None else None
        metrics["analyzers"].append({"angle_deg":angle,
            "filtered_radiance_sum":filtered,
            "fraction_radiance_retained":retained,
            "rejection_percent":rejection,
            "selective_rejection_percentage_points":rejection-50 if rejection is not None else None,
            "mean_selective_contrast":float(selective.mean()),
            "contrast_ratio_after_half_throughput_normalization":
                float(2*np.abs(delta).sum())/abs_contrast if abs_contrast>0 else None})
    return maps,metrics


def integrate_stokes(wavelengths_m, images, response):
    """Trapezoidal spectral energy response, before nonlinear polarization maps.

    Relative response samples are per incident spectral radiance, not QE.
    Returns unnormalized integrated channel Stokes (C,H,W,4).
    No extrapolation beyond the supplied optical nodes.
    """
    wave=np.asarray(wavelengths_m,dtype=float)
    stokes=np.asarray(images,dtype=float)
    weight=np.asarray(response,dtype=float)
    if wave.ndim!=1 or len(wave)<2 or not np.all(np.isfinite(wave)) or np.any(np.diff(wave)<=0):
        raise ValueError("Require increasing finite spectral nodes")
    if stokes.ndim!=4 or stokes.shape[0]!=len(wave) or stokes.shape[-1]!=4 or not np.all(np.isfinite(stokes)):
        raise ValueError("Require wavelength-aligned Stokes images")
    if weight.ndim!=2 or weight.shape[0]!=len(wave) or not np.all(np.isfinite(weight)) or np.any(weight<0):
        raise ValueError("Require nonnegative wavelength-aligned response")
    return np.trapezoid(stokes[:,None,...]*weight[:,:,None,None,None],wave,axis=0)
