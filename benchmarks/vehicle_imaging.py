"""Source-separated native vector acquisition of audited vehicle dust.

The diagnostic plane, normalized solar irradiance and target radiance are
illustrative. No vehicle surface, atmosphere outside the grid, thermal
emission, spectral sensor or calibrated exposure is inferred. Keep the
same archived parcel population, native medium and geometry for every
paired acquisition. The output is research screening, not a detection claim.
"""
import json
from dataclasses import asdict, replace
from importlib.metadata import version
from math import radians, fsum, pi, isfinite
import numpy as np

from dustphysics.imaging import polarized_scene, render_stokes
from dustphysics.instrument import ideal_dual_channel_detectability, linear_rejection
from dustphysics.spatial_phase import spatial_phase_medium


def source_metrics(background, target, clean, angles_deg):
    """Matched incident resources: normalized counts per common exposure scale.

    The common radiance-to-count conversion is unspecified and cancels only
    in ratios of pooled Poisson separation. Report raw radiance, not photons.
    Compare all predeclared angles; do not select an optimum on these seeds.
    """
    on=background+target
    total_background=float(background[...,0].sum())
    total_target=float(target[...,0].sum())
    clean_total=float(clean[...,0].sum())
    clean_separation=2*clean_total
    def weighted_dolp(image):
        total=float(image[...,0].sum())
        return float(np.hypot(image[...,1],image[...,2]).sum())/total if total>0 else None
    result={"background_intensity_weighted_dolp":weighted_dolp(background),
            "target_intensity_weighted_dolp":weighted_dolp(target),
            "background_mean_radiance":float(background[...,0].mean()),
            "target_mean_radiance":float(target[...,0].mean()),
            "clean_target_mean_radiance":float(clean[...,0].mean()),
            "target_radiance_retained":total_target/clean_total if clean_total>0 else None,
            "analyzers":[]}
    for degrees in angles_deg:
        angle=radians(degrees)
        dust=linear_rejection(background,parallel=1.,perpendicular=0.,angle_rad=angle)
        signal=linear_rejection(target,parallel=1.,perpendicular=0.,angle_rad=angle)
        dual=ideal_dual_channel_detectability(background,on,angle_rad=angle)
        i=float(dual["intensity_separation_squared"].sum())
        p=float(dual["polarized_separation_squared"].sum())
        a=dual["background_channels"][...,0]
        b=dual["target_present_channels"][...,0]
        variance=(a+b)/2
        fixed=float(np.divide((b-a)**2,variance,out=np.zeros_like(variance),where=variance>0).sum())
        result["analyzers"].append({
            "angle_deg":degrees,
            "dust_rejected_fraction":float(dust["rejected_radiance"].sum())/total_background if total_background>0 else None,
            "target_retained_fraction":float(signal["transmitted_radiance"].sum())/total_target if total_target>0 else None,
            "intensity_separation_squared_per_exposure_scale":i,
            "fixed_analyzer_separation_squared_per_exposure_scale":fixed,
            "dual_separation_squared_per_exposure_scale":p,
            "dual_separation_squared_increment_per_exposure_scale":p-i,
            "intensity_separation_relative_to_clean":float(np.sqrt(i/clean_separation)) if clean_separation>0 else None,
            "dual_separation_relative_to_clean":float(np.sqrt(p/clean_separation)) if clean_separation>0 else None,
            "fixed_gain":float(np.sqrt(fixed/i)) if i>0 else None,
            "dual_gain":float(np.sqrt(p/i)) if i>0 else None})
    return result


def loading_cases(rays, reference_view, reference_wavelength_m, depths):
    """One common loading per scenario, never a per-view or per-band rescaling."""
    view, = (ray for ray in rays if ray["name"]==reference_view)
    row, = (row for row in view["spectrum"] if row["wavelength_m"]==reference_wavelength_m)
    baseline = row["optical_depth"]
    if not isfinite(baseline) or baseline<=0:
        raise ValueError("Positive finite reference optical depth required")
    if any(not isfinite(tau) or tau<=0 for tau in depths) or len(depths)!=len(set(depths)):
        raise ValueError("Require distinct positive screening optical depths")
    return [{"requested_reference_tau":None,"reference_tau":baseline,"factor":1.},
            *({"requested_reference_tau":tau,"reference_tau":tau,"factor":tau/baseline}
              for tau in depths)]


def scale_loading(model, factor):
    """Uniformly scale all number densities, retaining the exact phase/albedo.

    Only valid as a prescribed frozen-population optical sensitivity, not
    a new carrier/dust simulation or an entrainment-law prediction.
    """
    if not isfinite(factor) or factor<=0:
        raise ValueError("Require a positive finite loading factor")
    original=model.volume.extinction
    with np.errstate(over="raise",under="ignore",invalid="raise"):
        extinction=np.asarray(original.astype(np.float64)*factor,dtype=original.dtype)
    if not np.all(np.isfinite(extinction)) or np.any((original>0)&(extinction<=0)):
        raise ArithmeticError("Scaled extinction outside native representation")
    return replace(model,volume=replace(model.volume,extinction=extinction))


def render_vehicle_screen(grid, parcels, samples, config, output, snapshot, rays):
    import mitsuba as mi
    mi.set_variant("scalar_mono_polarized")
    settings=config["imaging"]
    output.mkdir()
    selected={s.wavelength_m:s for s in samples}
    wavelengths=[nm*1e-9 for nm in settings["wavelengths_nm"]]
    if not wavelengths or len(wavelengths)!=len(set(wavelengths)):
        raise ValueError("Require distinct explicit imaging wavelengths")
    from dustphysics.coupling import cell_parcels
    cells=cell_parcels(parcels,grid)
    solid_fraction=max((fsum(p.multiplicity*pi/6*p.diameter_m**3 for p in items)/grid.cell_volume_m3
                        for items in cells.values()),default=0.)
    cases=loading_cases(rays,settings["loading_reference_view"],
                        settings["loading_reference_wavelength_m"],settings["reference_optical_depths"])
    illuminations=settings["illuminations"]
    if not illuminations or len({item["name"] for item in illuminations})!=len(illuminations):
        raise ValueError("Require distinct named illumination conditions")
    for item in illuminations:
        direction=np.asarray(item["direction"],dtype=float)
        if direction.shape!=(3,) or not np.all(np.isfinite(direction)) or not np.isclose(np.linalg.norm(direction),1.,rtol=0,atol=1e-12):
            raise ValueError("Require explicit unit illumination direction")
        if not isfinite(item["irradiance"]) or item["irradiance"]<=0:
            raise ValueError("Require positive finite illumination irradiance")
    seeds=settings["seeds"]
    if len(seeds)<2 or len(set(seeds))!=len(seeds):
        raise ValueError("Require independent replicate seeds")
    multipliers=settings["target_radiance_multipliers"]
    if not multipliers or len(multipliers)!=len(set(multipliers)) or any(not isfinite(f) or f<=0 for f in multipliers):
        raise ValueError("Require distinct positive target radiance multipliers")
    for case in cases:
        case["max_cell_solid_fraction"]=solid_fraction*case["factor"]
        if case["max_cell_solid_fraction"]>=1:
            raise ValueError("Unphysical scaled solid volume fraction")
    report={"loading_model":"uniform multiplicity scaling of one audited frozen CFD snapshot",
            "loading_cases":cases,"scope":settings["scope"],"snapshot":snapshot,
            "grid":asdict(grid),"configuration":config,"packages":{
            name:version(name) for name in ("eradiate-mitsuba","miepython","numpy")},
            "views":[]}
    arrays={}
    tr=mi.ScalarTransform4f
    for wi,wavelength in enumerate(wavelengths):
        sample=selected[wavelength]
        dusty=spatial_phase_medium(parcels,grid,sample,**settings["phase"])
        clean=spatial_phase_medium([],grid,sample,**settings["phase"])
        for vi,view in enumerate(config["views"]):
            camera=np.asarray(view["camera_m"],dtype=float)
            target=np.asarray(view["target_m"],dtype=float)
            forward=camera-target
            normal=forward/np.linalg.norm(forward)
            up=np.asarray(settings["camera_up"],dtype=float)
            horizontal=np.cross(up,normal)
            horizontal/=np.linalg.norm(horizontal)
            vertical=np.cross(normal,horizontal)
            # Native rectangle local x/y axes are camera horizontal/vertical;
            # its +z normal faces the sensor. Use explicit 3D frame.
            basis=np.eye(4)
            basis[:3,0]=horizontal*settings["target_width_m"]/2
            basis[:3,1]=vertical*settings["target_height_m"]/2
            basis[:3,2]=normal
            basis[:3,3]=target
            plane=tr(basis.tolist())
            sensor={"type":"perspective","fov":settings["horizontal_fov_deg"],"fov_axis":"x",
                    "to_world":tr.look_at(origin=camera.tolist(),target=target.tolist(),up=up.tolist()),
                    "film":{"type":"hdrfilm","width":settings["film_width"],"height":settings["film_height"],
                            "rfilter":{"type":"box"}},
                    "sampler":{"type":"independent","sample_count":settings["spp"]}}
            if all(a<=x<a+h*n for x,a,h,n in zip(camera,grid.origin_m,grid.spacing_m,grid.shape)):
                sensor["medium"]={"type":"ref","id":"dust_medium"}
            def acquire(model, *, illumination, emit, seed, spp):
                rectangle={"type":"rectangle","to_world":plane,
                           "bsdf":{"type":"diffuse","reflectance":0.}}
                if emit:
                    rectangle["emitter"]={"type":"area","radiance":settings["target_radiance"]}
                objects={"target":rectangle}
                if illumination is not None:
                    objects["sun"]={"type":"directional","direction":illumination["direction"],
                                    "irradiance":illumination["irradiance"]}
                scene=polarized_scene(model,sensor=sensor,objects=objects,max_depth=-1)
                return render_stokes(scene,seed=seed,spp=spp)
            prefix=f"wave{wi}_view{vi}"
            clean_image=acquire(clean,illumination=None,emit=True,seed=settings["seeds"][0],spp=settings["clean_spp"])
            arrays[f"{prefix}_clean"]=clean_image
            ray, = (ray for ray in rays if ray["name"]==view["name"])
            row, = (row for row in ray["spectrum"] if row["wavelength_m"]==wavelength)
            for li,case in enumerate(cases):
                model=scale_loading(dusty,case["factor"])
                case_prefix=f"{prefix}_load{li}"
                result={"view":view,"wavelength_m":wavelength,"material":asdict(sample),
                        "loading":case,"central_sightline_tau":row["optical_depth"]*case["factor"],
                        "component_count":model.component_count,"phase_weight_bytes":model.weight_bytes,
                        "array_prefix":case_prefix,"clean_array":f"{prefix}_clean","replicates":[]}
                # Target-originated transport is independent of illumination.
                # Reuse each paired target render across all solar geometries.
                targets=[]
                for seed in seeds:
                    target_image=acquire(model,illumination=None,emit=True,seed=seed,spp=settings["spp"])
                    arrays[f"{case_prefix}_seed{seed}_target"]=target_image
                    targets.append(target_image)
                mean_target=np.mean(targets,axis=0)
                for si,illumination in enumerate(illuminations):
                    backgrounds=[]
                    condition={**result,"illumination":illumination,
                               "background_array_prefix":f"{case_prefix}_sun{si}",
                               "replicates":[],"ensemble_mean":[]}
                    for seed,target_image in zip(seeds,targets):
                        background=acquire(model,illumination=illumination,emit=False,seed=seed,spp=settings["spp"])
                        arrays[f"{case_prefix}_sun{si}_seed{seed}_background"]=background
                        backgrounds.append(background)
                        for multiplier in multipliers:
                            metrics=source_metrics(background,multiplier*target_image,
                                                   multiplier*clean_image,settings["analyzer_angles_deg"])
                            condition["replicates"].append({"seed":seed,"target_radiance_multiplier":multiplier,**metrics})
                    # Evaluate nonlinear metrics on ensemble-averaged radiance,
                    # not just the average of noisy per-seed metric estimates.
                    mean_background=np.mean(backgrounds,axis=0)
                    for multiplier in multipliers:
                        metrics=source_metrics(mean_background,multiplier*mean_target,
                                               multiplier*clean_image,settings["analyzer_angles_deg"])
                        replicates=[row for row in condition["replicates"]
                                    if row["target_radiance_multiplier"]==multiplier]
                        for angle_index,analyzer in enumerate(metrics["analyzers"]):
                            for key in ("fixed_gain","dual_gain","dual_separation_squared_increment_per_exposure_scale"):
                                values=[row["analyzers"][angle_index][key] for row in replicates]
                                valid=[value for value in values if value is not None]
                                analyzer[f"{key}_replicate_range"]=[min(valid),max(valid)] if valid else None
                        summary={"target_radiance_multiplier":multiplier,**metrics}
                        condition["ensemble_mean"].append(summary)
                        print(json.dumps({"view":view["name"],"wavelength_m":wavelength,
                                          "loading_factor":case["factor"],"tau":condition["central_sightline_tau"],
                                          "illumination":illumination["name"],"replicate_count":len(seeds),
                                          **summary},allow_nan=False),flush=True)
                    report["views"].append(condition)
    np.savez_compressed(output/"stokes.npz",**arrays)
    with (output/"report.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
