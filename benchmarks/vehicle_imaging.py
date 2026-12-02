"""Source-separated native vector acquisition of audited vehicle dust.

The diagnostic plane, normalized solar irradiance and target radiance are
illustrative. No vehicle surface, atmosphere outside the grid, thermal
emission, spectral sensor or calibrated exposure is inferred. Keep the
same archived parcel population, native medium and geometry for every
paired acquisition. The output is research screening, not a detection claim.
"""
import json
from dataclasses import asdict
from importlib.metadata import version
from math import radians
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
    result={"background_mean_radiance":float(background[...,0].mean()),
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
            "fixed_gain":float(np.sqrt(fixed/i)) if i>0 else None,
            "dual_gain":float(np.sqrt(p/i)) if i>0 else None})
    return result


def render_vehicle_screen(grid, parcels, samples, config, output, snapshot):
    import mitsuba as mi
    mi.set_variant("scalar_mono_polarized")
    settings=config["imaging"]
    output.mkdir()
    selected={s.wavelength_m:s for s in samples}
    wavelengths=settings["wavelengths_m"]
    if not wavelengths or len(wavelengths)!=len(set(wavelengths)):
        raise ValueError("Require distinct explicit imaging wavelengths")
    report={"scope":settings["scope"],"snapshot":snapshot,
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
            def acquire(model, *, sun, emit, seed, spp):
                rectangle={"type":"rectangle","to_world":plane,
                           "bsdf":{"type":"diffuse","reflectance":0.}}
                if emit:
                    rectangle["emitter"]={"type":"area","radiance":settings["target_radiance"]}
                objects={"target":rectangle}
                if sun:
                    objects["sun"]={"type":"directional","direction":settings["solar_direction"],
                                    "irradiance":settings["solar_irradiance"]}
                scene=polarized_scene(model,sensor=sensor,objects=objects,max_depth=-1)
                return render_stokes(scene,seed=seed,spp=spp)
            prefix=f"wave{wi}_view{vi}"
            clean_image=acquire(clean,sun=False,emit=True,seed=settings["seeds"][0],spp=settings["clean_spp"])
            arrays[f"{prefix}_clean"]=clean_image
            result={"view":view,"wavelength_m":wavelength,"material":asdict(sample),
                    "component_count":dusty.component_count,"phase_weight_bytes":dusty.weight_bytes,
                    "array_prefix":prefix,"replicates":[]}
            for seed in settings["seeds"]:
                background=acquire(dusty,sun=True,emit=False,seed=seed,spp=settings["spp"])
                target_image=acquire(dusty,sun=False,emit=True,seed=seed,spp=settings["spp"])
                arrays[f"{prefix}_seed{seed}_background"]=background
                arrays[f"{prefix}_seed{seed}_target"]=target_image
                metrics=source_metrics(background,target_image,clean_image,settings["analyzer_angles_deg"])
                result["replicates"].append({"seed":seed,**metrics})
                print(json.dumps({"view":view["name"],"wavelength_m":wavelength,"seed":seed,**metrics},allow_nan=False),flush=True)
            report["views"].append(result)
    np.savez_compressed(output/"stokes.npz",**arrays)
    with (output/"report.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
