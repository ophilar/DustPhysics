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


def spectral_coefficients(wavelengths_m,response):
    """Node coefficients for the shared trapezoidal energy quadrature."""
    wave=np.asarray(wavelengths_m,dtype=float)
    weight=np.asarray(response,dtype=float)
    if wave.ndim!=1 or len(wave)<2 or not np.all(np.isfinite(wave)) or np.any(np.diff(wave)<=0):
        raise ValueError("Require increasing finite spectral nodes")
    if weight.ndim!=2 or weight.shape[0]!=len(wave) or not np.all(np.isfinite(weight)) or np.any(weight<0):
        raise ValueError("Require nonnegative wavelength-aligned response")
    # Collect the two adjacent trapezoid contributions into one coefficient
    # per node. Accumulate channel by channel without an N x C x H x W x 4
    # temporary. The quadrature and signed Stokes components are unchanged.
    spacing=np.diff(wave)
    widths=np.zeros_like(wave)
    widths[:-1]+=spacing/2
    widths[1:]+=spacing/2
    return weight*widths[:,None]


def integrate_stokes(wavelengths_m, images, response):
    """Integrate signed Stokes into unnormalized energy channels (C,H,W,4)."""
    coefficients=spectral_coefficients(wavelengths_m,response)
    result=None
    frames=iter(images)
    for coefficient in coefficients:
        frame=np.asarray(next(frames,None),dtype=float)
        if frame.ndim!=3 or frame.shape[-1]!=4 or not np.all(np.isfinite(frame)):
            raise ValueError("Require wavelength-aligned Stokes images")
        if result is None:
            result=np.zeros((coefficients.shape[1],*frame.shape),dtype=float)
        elif frame.shape!=result.shape[1:]:
            raise ValueError("Require wavelength-aligned Stokes images")
        for channel,factor in zip(result,coefficient,strict=True):
            channel+=frame*factor
    if next(frames,None) is not None:
        raise ValueError("Unexpected additional spectral image")
    return result


def rejection_precision(replicates, *, target_halfwidth_pp=None):
    """Pilot precision of the ratio of pooled filtered/unfiltered radiances.

    Replicate metrics must come from independent equal-effort batches;
    spectral batches may contain paired wavelengths, retaining covariance.
    Estimate uncertainty by linearizing the ratio, with a Student-t
    multiplier for a nominal pointwise 95% interval. This is approximate
    for a nonlinear ratio and small batch counts, not a sequential bound
    or a confidence interval for a data-optimized analyzer orientation.
    """
    from math import ceil, isfinite, sqrt
    from scipy.stats import t
    if target_halfwidth_pp is not None and (not isfinite(target_halfwidth_pp)
                                          or target_halfwidth_pp<=0):
        raise ValueError("Require positive finite pilot precision target")
    n=len(replicates)
    if n<2:
        raise ValueError("Require at least two independent pilot replicates")
    angles=[a["angle_deg"] for a in replicates[0]["analyzers"]]
    if any([a["angle_deg"] for a in m["analyzers"]]!=angles for m in replicates):
        raise ValueError("Require matched fixed analyzer orientations")
    intensity=np.array([m["unfiltered_radiance_sum"] for m in replicates],dtype=float)
    if not np.all(np.isfinite(intensity)) or np.any(intensity<0):
        raise ValueError("Require finite nonnegative unfiltered radiance")
    mean_i=float(intensity.mean())
    result={"replicate_count":n,"confidence_level_nominal":.95,
            "method":"paired ratio delta method, Student-t, fixed angles",
            "target_halfwidth_pp":target_halfwidth_pp,"analyzers":[]}
    # The radiance ratio can be precise even while absolute radiance is noisy.
    # Retain a separate pointwise batch uncertainty for the unfiltered sum.
    se_i=float(np.std(intensity,ddof=1)/sqrt(n))
    half_i=float(t.ppf(.975,n-1)*se_i)
    result["unfiltered_radiance_sum_precision"]={
        "mean":mean_i, "standard_error":se_i, "nominal_95_halfwidth":half_i,
        "relative_nominal_95_halfwidth_percent":100*half_i/mean_i if mean_i>0 else None}
    for j,angle in enumerate(angles):
        filtered=np.array([m["analyzers"][j]["filtered_radiance_sum"] for m in replicates],dtype=float)
        if (not np.all(np.isfinite(filtered)) or np.any(filtered<0)
                or np.any(filtered>intensity+1e-12*intensity)):
            raise ValueError("Require passive filtered radiance in every batch")
        row={"angle_deg":angle,"rejection_percent":None,"standard_error_pp":None,
             "nominal_95_halfwidth_pp":None,"estimated_independent_batches":None}
        if mean_i>0:
            fraction=float(filtered.mean()/mean_i)
            # Include numerator/denominator covariance, rather than treating
            # their photon noise independently or averaging per-seed ratios.
            influence=100*(filtered-fraction*intensity)/mean_i
            se=float(np.std(influence,ddof=1)/sqrt(n))
            half=float(t.ppf(.975,n-1)*se)
            row.update(rejection_percent=100*(1-fraction),standard_error_pp=se,
                       nominal_95_halfwidth_pp=half)
            if target_halfwidth_pp is not None and half>0:
                row["estimated_independent_batches"]=max(n,ceil(n*(half/target_halfwidth_pp)**2))
        result["analyzers"].append(row)
    counts=[a["estimated_independent_batches"] for a in result["analyzers"]
            if a["estimated_independent_batches"] is not None]
    result["estimated_batches_for_all_tested_angles"]=max(counts) if counts else None
    return result



def independent_confirmation_batches(pilot_groups, *, rejection_halfwidth_pp,
                                    radiance_relative_halfwidth_percent,
                                    min_batches,max_batches):
    """Choose a fixed, fresh confirmation sample size from separate pilot batches.

    Use the most demanding predeclared condition and observable. This is a
    variance-based planning estimate, not a sequential confidence bound.
    Confirmation must use independent seeds and report achieved precision.
    """
    from math import isfinite
    from scipy.stats import t
    if (any(type(n) is not int for n in (min_batches,max_batches))
            or not 2<=min_batches<=max_batches
            or not all(isfinite(x) and x>0 for x in
                       (rejection_halfwidth_pp,radiance_relative_halfwidth_percent))):
        raise ValueError("Require explicit positive precision targets and batch bounds")
    from math import sqrt
    required=min_batches
    unresolved=False
    count=0
    # For fixed pilot variance, predicted halfwidth decreases monotonically
    # with fresh sample size. Solve the actual Student-t criterion rather
    # than applying the smallest permissible sample's critical value to all n.
    def batches_for(normalized_sd):
        def meets(n):
            return normalized_sd*t.ppf(.975,n-1)/sqrt(n)<=1
        if not meets(max_batches):
            return None
        lo,hi=min_batches,max_batches
        while lo<hi:
            mid=(lo+hi)//2
            if meets(mid):
                hi=mid
            else:
                lo=mid+1
        return lo
    for rows in pilot_groups:
        count+=1
        precision=rejection_precision(rows)
        n=len(rows)
        pilot_critical=float(t.ppf(.975,n-1))
        limits=[(a["nominal_95_halfwidth_pp"],rejection_halfwidth_pp)
                for a in precision["analyzers"]]
        limits.append((precision["unfiltered_radiance_sum_precision"]["relative_nominal_95_halfwidth_percent"],
                       radiance_relative_halfwidth_percent))
        for half,target in limits:
            if half is None or not isfinite(half):
                unresolved=True
                continue
            estimate=batches_for(half/target*sqrt(n)/pilot_critical)
            if estimate is None:
                unresolved=True
            else:
                required=max(required,estimate)
    if not count:
        raise ValueError("Require pilot condition evidence")
    return {"confirmation_batches":max_batches if unresolved else min(required,max_batches),
            "pilot_conditions":count,"budget_limited_or_undefined":unresolved or required>max_batches,
            "rejection_halfwidth_pp":rejection_halfwidth_pp,
            "radiance_relative_halfwidth_percent":radiance_relative_halfwidth_percent,
            "method":"independent fixed-size confirmation from pilot delta-method variance"}



def integrated_batch_metrics(wavelengths_m,groups,response):
    """Integrate paired per-seed linear radiance sums, retaining spectral covariance.

    These are exactly the sufficient statistics for the fixed-angle
    rejection ratio and total radiance, up to floating point summation
    and passive analyzer roundoff. Do not integrate nonlinear ratios.
    """
    coefficients=spectral_coefficients(wavelengths_m,response)
    groups=list(groups)
    if len(groups)!=len(coefficients) or not groups[0]:
        raise ValueError("Require complete paired spectral pilot")
    seeds=[r["seed"] for r in groups[0]]
    angles=[a["angle_deg"] for a in groups[0][0]["analyzers"]]
    if len(set(seeds))!=len(seeds):
        raise ValueError("Duplicate pilot seeds")
    for rows in groups:
        if ([r["seed"] for r in rows]!=seeds
                or any([a["angle_deg"] for a in r["analyzers"]]!=angles for r in rows)):
            raise ValueError("Unmatched spectral pilot seeds or analyzers")
        rejection_precision(rows)
    from math import fsum
    return [[{"seed":seed,
              "unfiltered_radiance_sum":fsum(float(w)*rows[j]["unfiltered_radiance_sum"]
                                              for w,rows in zip(weights,groups,strict=True)),
              "analyzers":[{"angle_deg":angle,
                  "filtered_radiance_sum":fsum(float(w)*rows[j]["analyzers"][i]["filtered_radiance_sum"]
                                               for w,rows in zip(weights,groups,strict=True))}
                  for i,angle in enumerate(angles)]}
             for j,seed in enumerate(seeds)] for weights in coefficients.T]


def confirmation_precision_met(precision,targets):
    widths=[a["nominal_95_halfwidth_pp"] for a in precision["analyzers"]]
    radiance=precision["unfiltered_radiance_sum_precision"]["relative_nominal_95_halfwidth_percent"]
    return (bool(widths) and all(h is not None and h<=targets["rejection_halfwidth_pp"] for h in widths)
            and radiance is not None and radiance<=targets["radiance_relative_halfwidth_percent"])
