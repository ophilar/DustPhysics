"""Source-separated native vector acquisition of audited vehicle dust.

The diagnostic plane, normalized solar irradiance and target radiance are
illustrative. Uniform LTE thermal emission uses a native equilibrium
complement. No vehicle surface, external atmosphere, spectral sensor
or calibrated exposure is inferred. Keep the
same archived parcel population, native medium and geometry for every
paired acquisition. The output is research screening, not a detection claim.
"""
import json
from time import perf_counter
from dataclasses import asdict, replace
from importlib.metadata import version
from math import radians, pi, isfinite
import numpy as np

from dustphysics.imaging import polarized_scene, render_stokes, CPU_VARIANT
from dustphysics.instrument import ideal_dual_channel_detectability, linear_rejection
from dustphysics.spatial_phase import spatial_phase_medium


def source_metrics(background, target, clean, angles_deg, *, clean_background=None):
    """Matched incident resources: normalized counts per common exposure scale.

    The common radiance-to-count conversion is unspecified and cancels only
    in ratios of pooled Poisson separation. Report raw radiance, not photons.
    Compare all predeclared angles; do not select an optimum on these seeds.
    """
    on=background+target
    total_background=float(background[...,0].sum())
    total_target=float(target[...,0].sum())
    clean_total=float(clean[...,0].sum())
    if clean_background is None:
        clean_separation=2*clean_total
    else:
        variance=clean_background[...,0]+clean[...,0]/2
        clean_separation=float(np.divide(clean[...,0]**2,variance,
                              out=np.zeros_like(variance),where=variance>0).sum())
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
            "background_rejected_fraction":float(dust["rejected_radiance"].sum())/total_background if total_background>0 else None,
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


def acquisition_profile(config, mode, profile):
    """Resolve a named numerical experiment without changing the reference loading grid."""
    from copy import deepcopy
    from math import prod
    resolved=deepcopy(config)
    settings=resolved["imaging"]
    from benchmarks.foam_replay_plan import profile_controls
    controls=profile_controls(resolved,profile)
    settings["profiles"][profile]=controls
    if "mixed_illumination" in controls:
        spec=controls["mixed_illumination"]
        ratios=spec["direct_to_sky_irradiance"]
        if not ratios or len(set(ratios))!=len(ratios) or any(
                not isfinite(r) or r<=0 for r in ratios):
            raise ValueError("Require distinct positive finite directional-to-sky irradiance ratios")
        source, = (s for s in settings["visible"]["illuminations"]
                   if s["name"]==spec["direction_name"])
        direction=np.asarray(source["direction"],dtype=float)
        if direction.shape!=(3,) or not np.all(np.isfinite(direction)) or not np.isclose(
                np.linalg.norm(direction),1.,rtol=0,atol=1e-12):
            raise ValueError("Require explicit unit directional illumination")
        for band_name in controls["modes"]:
            sky, = (s for s in controls["diffuse_illuminations"][band_name]
                    if s["name"]==spec["diffuse_name"])
            controls["diffuse_illuminations"][band_name]=[
                {**sky,"name":f"sky_ground_direct_{ratio:g}",
                 "direct_to_sky_irradiance":ratio,"direction":source["direction"]}
                for ratio in ratios]
    if controls.get("ground_solar"):
        from math import sin, cos, radians
        if mode!="visible" or "ground_solar" not in settings:
            raise ValueError("Require explicit ground-level solar spectrum")
        zenith=radians(settings["ground_solar"]["solar_zenith_deg"])
        controls["diffuse_illuminations"]={"visible":[{"name":"astm_g173_transverse",
            "direction":[0.,sin(zenith),-cos(zenith)]}]}
    if mode not in controls["modes"]:
        raise ValueError("Profile is not configured for this spectral band")
    if "wavelength_nm" in controls and controls["wavelength_nm"] not in settings[mode]["wavelengths_nm"]:
        raise ValueError("Profile wavelength is outside the band")
    factor=controls["grid_refinement"]
    film=controls["film_refinement"]
    if any(type(n) is not int or n<1 for n in (factor,film)):
        raise ValueError("Require positive integer grid and film refinements")
    grid=resolved["grid"]
    grid["spacing_m"]=[h/factor for h in grid["spacing_m"]]
    grid["shape"]=[n*factor for n in grid["shape"]]
    settings["film_width"]*=film
    settings["film_height"]*=film
    # Existing exact-size blend storage scales with the voxel count.
    overrides=controls.get("phase_overrides",{})
    if set(overrides)-{"max_components","max_weight_bytes","max_table_values","angular_grid"}:
        raise ValueError("Unknown phase resource override")
    settings["phase"].update(overrides)
    settings["phase"]["max_weight_bytes"]*=factor**3
    if "phase_tolerance" in controls:
        settings["phase"]["tolerance"]=controls["phase_tolerance"]
    if controls.get("native_temperature"):
        if mode!="thermal" or controls.get("objective")!="cloud" or controls["loading_selection"]!=[None]:
            raise ValueError("Native temperatures require actual-loading thermal cloud acquisition")
        environment=controls["environment_k"]
        if not isfinite(environment) or environment<=0:
            raise ValueError("Require explicit positive thermal environment temperature")
        settings["cloud"]["temperature_cases"]=[{"name":"native_temperature",
                                                  "environment_k":environment}]
    band=settings[mode]
    for key in ("seeds","spp","clean_spp","illuminations"):
        if key in controls:
            band[key]=deepcopy(controls[key])
    return resolved,controls


def acquisition_conditions(config, mode, profile, reference_rays):
    """Single authority for planned acquisition axes, independent of results."""
    settings=config["imaging"]
    band=settings[mode]
    controls=settings["profiles"][profile]
    cloud=controls.get("objective")=="cloud"
    diffuse=controls.get("diffuse_illuminations")
    thermal=mode=="thermal" and controls.get("radiation_component")!="external_scattering"
    all_cases=loading_cases(reference_rays,settings["loading_reference_view"],
                            settings["loading_reference_wavelength_m"],settings["reference_optical_depths"])
    requested=controls["loading_selection"]
    cases=[case for case in all_cases if case["requested_reference_tau"] in requested]
    if not cases or len(cases)!=len(requested):
        raise ValueError("Unknown, empty or duplicate loading in acquisition profile")
    illuminations=([None] if thermal else diffuse[mode] if diffuse else
                   settings["visible"]["illuminations"] if cloud and mode=="thermal" else band["illuminations"])
    if not illuminations or (not thermal and len({i["name"] for i in illuminations})!=len(illuminations)):
        raise ValueError("Require distinct named illumination conditions")
    seeds=band["seeds"]
    if len(seeds)<2 or len(set(seeds))!=len(seeds):
        raise ValueError("Require independent replicate seeds")
    return cloud,thermal,cases,illuminations,seeds


def cloud_condition_inventory(report):
    """Validate all planned cloud geometries, loadings, scenarios and seeds."""
    config=report["configuration"]
    cloud,thermal,loads,lights,seeds=acquisition_conditions(
        config,report["mode"],report["profile"],report["reference_loading_rays"])
    if not cloud or report["objective"]!="cloud" or report["complete"] is not True:
        raise ValueError("Require completed cloud acquisition")
    scenarios=config["imaging"]["cloud"]["temperature_cases"] if thermal else [{"name":"external_scatter"}]
    expected={}
    for vi,view in enumerate(config["views"]):
        for li,load in enumerate(loads):
            for light in lights:
                kind="equilibrium_boundary" if thermal else light["name"]
                for ci,scenario in enumerate(scenarios):
                    key=(view["name"],load["requested_reference_tau"],
                         None if light is None else light["name"],scenario["name"])
                    if key in expected:
                        raise ValueError("Duplicate planned cloud condition")
                    expected[key]=(view,load,light,scenario,f"wave0_view{vi}_load{li}_{kind}_scenario{ci}")
    actual={}
    angles=config["imaging"]["analyzer_angles_deg"]
    for view in report["views"]:
        for case in view["cloud_cases"]:
            key=(view["view"]["name"],view["loading"]["requested_reference_tau"],
                 None if view["illumination"] is None else view["illumination"]["name"],case["name"])
            if key in actual or key not in expected:
                raise ValueError("Unexpected or duplicate cloud condition")
            geometry,load,light,scenario,prefix=expected[key]
            if (view["view"]!=geometry or view["illumination"]!=light
                    or any(view["loading"][k]!=v for k,v in load.items())
                    or any(case[k]!=v for k,v in scenario.items())
                    or case["array_prefix"]!=prefix
                    or [row["seed"] for row in case["replicates"]]!=list(seeds)
                    or any([a["angle_deg"] for a in row["analyzers"]]!=angles for row in case["replicates"])):
                raise ValueError("Cloud condition differs from planned acquisition")
            actual[key]=(view,case)
    if set(actual)!=set(expected):
        raise ValueError("Incomplete planned cloud condition inventory")
    return actual


def confirmation_resource_usage(config,mode,profile,reference_rays,wavelength_count,batches):
    """Exact primary-ray and raw array payload accounting for cloud acquisition."""
    cloud,thermal,loads,lights,_=acquisition_conditions(config,mode,profile,reference_rays)
    if not cloud:
        raise ValueError("Confirmation budget is for cloud acquisition")
    settings=config["imaging"]
    band=settings[mode]
    dimensions=(settings["film_width"],settings["film_height"],band["spp"],wavelength_count,batches)
    if any(type(n) is not int or n<1 for n in dimensions):
        raise ValueError("Require positive integer confirmation dimensions")
    pixels=dimensions[0]*dimensions[1]
    conditions=len(config["views"])*len(loads)*len(lights)*wavelength_count
    scenarios=len(settings["cloud"]["temperature_cases"]) if thermal else 1
    # Raw seed Stokes frames, derived scenario seed Stokes frames, three
    # mean Stokes frames and six scalar maps plus three maps per analyzer.
    derived=32*(batches+3)+8*(6+3*len(settings["analyzer_angles_deg"]))
    passes=2 if settings["profiles"][profile].get("native_temperature") else 1
    raw=conditions*pixels*(32*batches*passes+scenarios*derived)
    if wavelength_count>1:
        channels=len(settings["cloud"]["spectral_responses"][mode]["channels"])
        raw+=(conditions//wavelength_count)*pixels*scenarios*channels*derived
    return {"primary_samples":conditions*pixels*band["spp"]*batches*passes,
            "raw_array_bytes":raw}


def confirmation_batch_limit(config,mode,profile,reference_rays,wavelength_count,*,max_primary_samples,max_raw_array_bytes):
    if any(type(n) is not int or n<1 for n in (max_primary_samples,max_raw_array_bytes)):
        raise ValueError("Require explicit positive aggregate confirmation budgets")
    one=confirmation_resource_usage(config,mode,profile,reference_rays,wavelength_count,1)
    two=confirmation_resource_usage(config,mode,profile,reference_rays,wavelength_count,2)
    marginal=two["raw_array_bytes"]-one["raw_array_bytes"]
    fixed=one["raw_array_bytes"]-marginal
    return min(max_primary_samples//one["primary_samples"],(max_raw_array_bytes-fixed)//marginal)


def acquisition_backend(report):
    """Identity of reconstruction, storage and native tracking, apart from device."""
    return {"optical_storage":report.get("optical_storage","dense"),
            "hierarchy_sha256":report.get("reconstruction",{}).get("field_sha256"),
            "sparse_majorant":report.get("sparse_majorant")}


def validate_confirmation_identity(controls, *, snapshot, mode, wavelength_nm, variant, wheel, backend=None):
    confirmation=controls.get("confirmation")
    if confirmation is not None:
        if (snapshot!=confirmation["snapshot"] or mode!=confirmation["mode"]
                or wavelength_nm not in confirmation["wavelengths_nm"]
                or variant!=confirmation["native_variant"] or wheel!=confirmation["native_wheel"]
                or (backend if backend is not None else acquisition_backend({}))!=
                   confirmation.get("backend",acquisition_backend({}))):
            raise ValueError("Confirmation differs from pilot acquisition identity")


def sparse_replay_budget(leaf_count, max_transfer_bytes, *, native_temperature, tracking):
    """Budget the exact level-zero benchmark's separate native transfers."""
    if type(leaf_count) is not int or leaf_count < 0:
        raise ValueError("Require nonnegative sparse leaf count")
    if type(max_transfer_bytes) is not int or max_transfer_bytes < 1:
        raise ValueError("Require positive sparse replay transfer budget")
    if tracking is not None and tuple(tracking["extremum_resolution"]) != (1,1,1):
        raise ValueError("Exact sparse replay requires global tracking in both references")
    optical_bytes = max(1,leaf_count)*24*(3 if native_temperature else 2)
    if optical_bytes > max_transfer_bytes:
        raise ValueError("Sparse replay optical transfer budget exceeded")
    return optical_bytes, max_transfer_bytes-optical_bytes


def prepare_replay_models(parcels, grid, sample, *, cloud, phase_settings, preparation,
                          sparse_transfer_budget, native_temperature, tracking, hierarchical_counts=None):
    """Prepare only models consumed by this acquisition; time their setup.

    Cloud backgrounds are computed directly, so a clean volume is unnecessary.
    A sparse target acquisition retains its clean model in sparse storage too.
    The transfer budget applies separately to each model, not to peak VRAM.
    """
    start=perf_counter()
    sparse=sparse_transfer_budget is not None
    options=dict(phase_settings)
    optical_transfer=None
    if sparse:
        from dustphysics.coupling import cell_diameter_counts
        counts=hierarchical_counts if hierarchical_counts is not None else {
            (0,cell):row for cell,row in cell_diameter_counts(parcels,grid).items()}
        optical_transfer,phase_budget=sparse_replay_budget(len(counts),sparse_transfer_budget,
            native_temperature=native_temperature,tracking=tracking)
        options["max_weight_bytes"]=phase_budget
        dusty=spatial_phase_medium(counts,grid,sample,preparation=preparation,
                                    hierarchical=True,**options)
    else:
        dusty=spatial_phase_medium(parcels,grid,sample,preparation=preparation,**options)
    receipt={"wavelength_m":sample.wavelength_m,"seconds":perf_counter()-start,
        "coefficient_array_bytes":dusty.volume.extinction.nbytes+dusty.volume.albedo.nbytes,
        "packed_index_bytes":dusty.volume.index.nbytes if sparse else 0,
        "phase_weight_bytes":dusty.weight_bytes,
        "phase_weight_byte_scope":"transfer" if sparse else "dense_field",
        "optical_transfer_bytes":optical_transfer}
    clean=None
    receipt["clean_model_seconds"]=None
    if not cloud:
        start=perf_counter()
        clean=spatial_phase_medium({},grid,sample,hierarchical=True,**options) if sparse else (
            spatial_phase_medium([],grid,sample,**options))
        receipt["clean_model_seconds"]=perf_counter()-start
    return dusty,clean,optical_transfer,receipt


def render_vehicle_screen(grid, parcels, samples, config, output, snapshot, rays, *, mode, wavelength_nm, profile, reference_rays, variant=CPU_VARIANT,
                          wheel=None, wheel_sha256=None, preparation=None, sparse_transfer_budget=None, reconstruction=None, sparse_majorant=None):
    from dustphysics.imaging import admit_polarized_renderer
    native_wheel=admit_polarized_renderer(variant,wheel=wheel,wheel_sha256=wheel_sha256)
    import mitsuba as mi
    settings=config["imaging"]
    band=settings[mode]
    controls=settings["profiles"][profile]
    cloud=controls.get("objective")=="cloud"
    diffuse=controls.get("diffuse_illuminations")
    thermal=mode=="thermal" and controls.get("radiation_component")!="external_scattering"
    native_temperature=bool(controls.get("native_temperature"))
    if native_temperature and (not thermal or not cloud or native_wheel is None):
        raise ValueError("Native temperature rendering requires the reviewed source-built thermal kernel")
    sparse=sparse_transfer_budget is not None
    storage=("adaptive_hierarchy_sparse" if reconstruction is not None else
             "exact_level_zero_sparse" if sparse else "dense")
    backend=acquisition_backend({"optical_storage":storage,"sparse_majorant":sparse_majorant,
                                 "reconstruction":reconstruction["receipt"] if reconstruction is not None else {}})
    validate_confirmation_identity(controls,snapshot=snapshot,mode=mode,wavelength_nm=wavelength_nm,
                                   variant=variant,wheel=native_wheel,backend=backend)
    if sparse_majorant is not None and not sparse:
        raise ValueError("Local sparse majorants require sparse replay")
    if reconstruction is not None and (not sparse or reconstruction["payload"]["thermal"]!=native_temperature):
        raise ValueError("Adaptive field requires matching sparse/thermal replay")
    if sparse and native_wheel is None:
        raise ValueError("Sparse replay requires reviewed native wheel")
    if sparse:
        sparse_replay_budget(0,sparse_transfer_budget,native_temperature=native_temperature,
                             tracking=controls.get("tracking"))
    output.mkdir()
    selected={s.wavelength_m:s for s in samples}
    # Match configured decimal nanometre nodes to already loaded material
    # samples. Do not reconstruct the visible and LWIR float representations.
    wavelengths=[s.wavelength_m for s in samples
                 if round(s.wavelength_m*1e9,9) in band["wavelengths_nm"]]
    if wavelength_nm not in band["wavelengths_nm"]:
        raise ValueError("Requested wavelength is outside configured band")
    wavelengths=[w for w in wavelengths if round(w*1e9,9)==wavelength_nm]
    if len(wavelengths)!=1:
        raise ValueError("Require one exact published material node per shard")
    from dustphysics.coupling import cell_parcels, parcel_sampling_summary
    cells=cell_parcels(parcels,grid)
    if native_temperature and any(p.temperature_k is None for items in cells.values() for p in items):
        raise ValueError("Native temperature profile requires actual exported particle T")
    sampling=parcel_sampling_summary(cells,grid)
    print(json.dumps({"parcel_sampling":sampling,"grid":asdict(grid)},allow_nan=False),flush=True)
    solid_fraction=sampling["max_cell_solid_fraction"]
    if reconstruction is not None:
        solid_fraction=max((v/(grid.cell_volume_m3*8**key[0])
                            for key,v in reconstruction["volumes"].items()),default=0.)
    if "wavelength_nm" in controls and wavelength_nm!=controls["wavelength_nm"]:
        raise ValueError("Wavelength does not match acquisition profile")
    cloud,thermal,cases,illuminations,seeds=acquisition_conditions(config,mode,profile,reference_rays)
    if "confirmation" in controls:
        budget=controls["confirmation"]
        usage=confirmation_resource_usage(config,mode,profile,reference_rays,len(budget["wavelengths_nm"]),len(seeds))
        if (usage["primary_samples"]>budget["max_primary_samples"]
                or usage["raw_array_bytes"]>budget["max_raw_array_bytes"]):
            raise ValueError("Aggregate confirmation budget exceeded")
    if thermal:
        scenarios=settings["cloud"]["temperature_cases"] if cloud else band["temperature_cases"]
        if not scenarios or len({item["name"] for item in scenarios})!=len(scenarios):
            raise ValueError("Require distinct named temperature cases")
        from dustphysics.thermal import thermal_acquisition
    else:
        # Matched propagation directions across visible and LWIR scattering.
        for item in (() if diffuse else illuminations):
            direction=np.asarray(item["direction"],dtype=float)
            if direction.shape!=(3,) or not np.all(np.isfinite(direction)) or not np.isclose(np.linalg.norm(direction),1.,rtol=0,atol=1e-12):
                raise ValueError("Require explicit unit illumination direction")
            if not isfinite(item["irradiance"]) or item["irradiance"]<=0:
                raise ValueError("Require positive finite illumination irradiance")
        if cloud:
            scenarios=[{"name":"external_scatter"}]
        else:
            multipliers=band["target_radiance_multipliers"]
            if not multipliers or len(multipliers)!=len(set(multipliers)) or any(not isfinite(f) or f<=0 for f in multipliers):
                raise ValueError("Require distinct positive target radiance multipliers")
            scenarios=[{"target_radiance_multiplier":factor} for factor in multipliers]
    def metrics_for(background,target,clean,scenario,wavelength):
        if thermal:
            off,signal,clean_signal,clean_off,emitted=thermal_acquisition(
                wavelength,**{key:scenario[key] for key in ("dust_k","environment_k","target_k")},
                unit_boundary=background,unit_target=target,clean_unit_target=clean)
            metrics=source_metrics(off,signal,clean_signal,settings["analyzer_angles_deg"],
                                   clean_background=clean_off)
            metrics["dust_emission_mean_radiance"]=float(emitted[...,0].mean())
            metrics["dust_emission_min_pixel_radiance"]=float(emitted[...,0].min())
            metrics["dust_emission_nonphysical_pixels"]=int(np.count_nonzero(
                (emitted[...,0]<0)|(np.linalg.norm(emitted[...,1:],axis=-1)>emitted[...,0])))
            return metrics,emitted
        factor=scenario["target_radiance_multiplier"]
        return source_metrics(background,factor*target,factor*clean,settings["analyzer_angles_deg"]),None
    for case in cases:
        case["max_cell_solid_fraction"]=solid_fraction*case["factor"]
        if case["max_cell_solid_fraction"]>=1:
            raise ValueError("Unphysical scaled solid volume fraction")
    report={"loading_model":"uniform multiplicity scaling of one audited frozen CFD snapshot",
            "loading_cases":cases,"scope":controls.get("scope",band["scope"]),"mode":mode,"profile":profile,
            "radiation_component":("total_thermal_observed" if thermal else "external_scattering") if cloud else "target_study",
            "reference_loading_rays":reference_rays,
            "analyzer_metric_scope":"total observed attenuation, not external scattering rejection" if thermal and cloud else "external scattering rejection" if cloud else "target study",
            "radiance_units":"W m^-3 sr^-1" if thermal or (diffuse and mode=="thermal") or controls.get("ground_solar") else "normalized monochromatic radiance","snapshot":snapshot,
            "grid":asdict(grid),"parcel_sampling":sampling,"configuration":config,"native_variant":mi.variant(),
            "wavelength_nm":wavelength_nm,"native_wheel":native_wheel,
            "backend_admission":"reference" if variant==CPU_VARIANT else "experimental CUDA; compare with CPU before acceptance",
            "packages":{
            name:version(name) for name in ("eradiate-mitsuba","drjit","miepython","numpy")},
            "objective":"cloud" if cloud else "target","complete":False,"views":[]}
    report["optical_storage"]=storage
    if reconstruction is not None:
        report["reconstruction"]=reconstruction["receipt"]
    report["sparse_transfer_budget_bytes"]=sparse_transfer_budget
    report["sparse_majorant"]=sparse_majorant
    report["model_preparation"]=[]
    if native_temperature:
        report["temperature_source"]="native parcel T; no isothermal substitution"
    from dustphysics.stokes_archive import StokesArchive
    arrays=StokesArchive(output)
    def checkpoint():
        (output/"report.partial.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        (output/"report.partial.json").replace(output/"report.json")
    tr=mi.ScalarTransform4f
    for wi,wavelength in enumerate(wavelengths):
        sample=selected[wavelength]
        dusty,clean,optical_transfer,receipt=prepare_replay_models(parcels,grid,sample,
            cloud=cloud,phase_settings=settings["phase"],preparation=preparation,
            sparse_transfer_budget=sparse_transfer_budget,native_temperature=native_temperature,
            tracking=controls.get("tracking"),
            hierarchical_counts=reconstruction["counts"] if reconstruction is not None else None)
        report["model_preparation"].append(receipt)
        receipt["native_thermal_preparation_seconds"]=None
        if native_temperature:
            start=perf_counter()
            from dustphysics.thermal import parcel_thermal_optics,planck_wavelength
            if reconstruction is not None:
                from dustphysics.thermal import hierarchical_thermal_optics
                native_cells,native_sources=hierarchical_thermal_optics(
                    reconstruction["leaves"],grid,[sample],preparation=preparation)
            else:
                native_cells,native_sources=parcel_thermal_optics(parcels,grid,[sample],preparation=preparation)
            ambient=planck_wavelength(wavelength,scenarios[0]["environment_k"])
            if ambient<=0:
                raise ValueError("Ambient radiance must be representable")
            normalized_sources={i:{w:j/ambient for w,j in values.items()}
                                for i,values in native_sources.items()}
            if sparse and reconstruction is None:
                native_cells={(0,cell):row for cell,row in native_cells.items()}
                normalized_sources={(0,cell):row for cell,row in normalized_sources.items()}
            receipt["native_thermal_preparation_seconds"]=perf_counter()-start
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
            if thermal:
                # Closed black target: front face at the same diagnostic plane.
                half=band["target_thickness_m"]/2
                basis[:3,2]=normal*half
                basis[:3,3]=target-normal*half
            plane=tr(basis.tolist())
            sensor={"type":"perspective","fov":settings["horizontal_fov_deg"],"fov_axis":"x",
                    "to_world":tr.look_at(origin=camera.tolist(),target=target.tolist(),up=up.tolist()),
                    "film":{"type":"hdrfilm","width":settings["film_width"],"height":settings["film_height"],
                            "rfilter":{"type":"box"}},
                    "sampler":{"type":"independent","sample_count":band["spp"]}}
            if all(a<=x<a+h*n for x,a,h,n in zip(camera,grid.origin_m,grid.spacing_m,grid.shape)):
                sensor["medium"]={"type":"ref","id":"dust_medium"}
            def build_scene(model, *, illumination, emit, equilibrium=False, native_source=False):
                rectangle={"type":"cube" if thermal else "rectangle","to_world":plane}
                if thermal:
                    from dustphysics.thermal import diffuse_thermal_boundary
                    rectangle.update(diffuse_thermal_boundary(1.,1. if emit else 0.))
                else:
                    rectangle["bsdf"]={"type":"diffuse","reflectance":0.}
                    if emit:
                        rectangle["emitter"]={"type":"area","radiance":band["target_radiance"]}
                objects={} if cloud else {"target":rectangle}
                if equilibrium:
                    objects["environment"]={"type":"constant","radiance":1.}
                if illumination is not None:
                    if diffuse:
                        from dustphysics.imaging import diffuse_environment
                        if mode=="thermal":
                            from dustphysics.thermal import planck_wavelength
                            upper=planck_wavelength(wavelength,illumination["sky_k"])
                            lower=planck_wavelength(wavelength,illumination["ground_k"])
                        elif controls.get("ground_solar"):
                            node, = (n for n in settings["ground_solar"]["nodes"] if n["wavelength_nm"]==wavelength_nm)
                            upper,lower=node["sky_radiance"],node["ground_radiance"]
                            objects["sun"]={"type":"directional","direction":illumination["direction"],
                                            "irradiance":node["direct_irradiance"]}
                        else:
                            upper,lower=illumination["sky_radiance"],illumination["ground_radiance"]
                        objects["environment"]=diffuse_environment(upper,lower,**controls["diffuse_environment"])
                        if "direct_to_sky_irradiance" in illumination:
                            # E is the irradiance normal to the collimated beam.
                            # pi*L_sky is the diffuse irradiance onto a horizontal
                            # plane for the uniform upper hemisphere alone.
                            irradiance=illumination["direct_to_sky_irradiance"]*pi*upper
                            if not isfinite(irradiance) or irradiance<=0:
                                raise ValueError("Require positive finite directional irradiance")
                            objects["sun"]={"type":"directional","direction":illumination["direction"],
                                            "irradiance":irradiance}
                    else:
                        objects["sun"]={"type":"directional","direction":illumination["direction"],
                                        "irradiance":illumination["irradiance"]}
                if native_source:
                    objects["environment"]={"type":"constant","radiance":0.}
                    return polarized_scene(model,sensor=sensor,objects=objects,max_depth=-1,
                                          thermal_cells=native_cells,thermal_emissivity=normalized_sources,
                                          tracking=controls.get("tracking") if sparse else None,
                                          max_sparse_transfer_bytes=optical_transfer,
                                          sparse_majorant=sparse_majorant)
                from dustphysics.transport import PackedOpticalVolume
                return polarized_scene(model,sensor=sensor,objects=objects,max_depth=-1,
                                      hide_emitters=bool(diffuse),tracking=controls.get("tracking"),
                                      max_sparse_transfer_bytes=optical_transfer
                                      if isinstance(model.volume,PackedOpticalVolume) else None,
                                      sparse_majorant=sparse_majorant)
            prefix=f"wave{wi}_view{vi}"
            if not cloud:
                clean_sum=None
                scene=build_scene(clean,illumination=None,emit=True)
                for seed in seeds:
                    image=render_stokes(scene,seed=seed,spp=band["clean_spp"])
                    arrays[f"{prefix}_seed{seed}_clean"]=image
                    if clean_sum is None:
                        clean_sum=image.copy()
                    else:
                        clean_sum+=image
                clean_image=clean_sum/len(seeds)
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
                if cloud:
                    from dustphysics.cloud_acquisition import cloud_maps, rejection_precision
                    from dustphysics.thermal import isothermal_cloud_acquisition
                    for si,illumination in enumerate(illuminations):
                        kind="equilibrium_boundary" if thermal else illumination["name"]
                        base=f"{case_prefix}_{kind}"
                        raw_sum=None
                        start=perf_counter()
                        scene=build_scene(model,illumination=illumination,emit=False,equilibrium=thermal)
                        if native_temperature:
                            emission_scene=build_scene(model,illumination=None,emit=False,native_source=True)
                        emission_sum=None
                        build_seconds=perf_counter()-start
                        render_seconds=[]
                        emission_render_seconds=[]
                        for seed in seeds:
                            start=perf_counter()
                            image=render_stokes(scene,seed=seed,spp=band["spp"])
                            render_seconds.append(perf_counter()-start)
                            arrays[f"{base}_seed{seed}_raw"]=image
                            if native_temperature:
                                start=perf_counter()
                                emitted=render_stokes(emission_scene,seed=seed,spp=band["spp"])
                                emission_render_seconds.append(perf_counter()-start)
                                arrays[f"{base}_seed{seed}_emission"]=emitted
                                if emission_sum is None:
                                    emission_sum=emitted.copy()
                                else:
                                    emission_sum+=emitted
                            if raw_sum is None:
                                raw_sum=image.copy()
                            else:
                                raw_sum+=image
                        ensemble=raw_sum/len(seeds)
                        condition={**result,"illumination":illumination,"cloud_cases":[],
                                   "timing":{"scene_build_seconds":build_seconds,
                                             "render_seconds":render_seconds,
                                             "emission_render_seconds":emission_render_seconds}}
                        cloud_scenarios=scenarios
                        for ci,scenario in enumerate(cloud_scenarios):
                            def observed(image,source=None):
                                if native_temperature:
                                    if source is None:
                                        raise ValueError("Native thermal source pass is missing")
                                    clean=np.zeros_like(image)
                                    clean[...,0]=ambient
                                    emitted=ambient*source
                                    return ambient*image+emitted,clean,emitted
                                if thermal:
                                    return isothermal_cloud_acquisition(wavelength,
                                        dust_k=scenario["dust_k"],environment_k=scenario["environment_k"],
                                        unit_boundary=image)
                                return image,np.zeros_like(image),image
                            image,background,emission=observed(ensemble,
                                emission_sum/len(seeds) if native_temperature else None)
                            maps,metrics=cloud_maps(image,background,settings["analyzer_angles_deg"])
                            key=f"{base}_scenario{ci}"
                            arrays[f"{key}_observed"]=image
                            arrays[f"{key}_clean"]=background
                            arrays[f"{key}_dust_source"]=emission
                            arrays.update({f"{key}_{name}":value for name,value in maps.items()})
                            per_seed=[]
                            for seed in seeds:
                                raw_image=arrays.read(f"{base}_seed{seed}_raw")
                                obs,off,_=observed(raw_image,
                                    arrays.read(f"{base}_seed{seed}_emission") if native_temperature else None)
                                _,m=cloud_maps(obs,off,settings["analyzer_angles_deg"])
                                per_seed.append({"seed":seed,**m})
                                arrays[f"{key}_seed{seed}_observed"]=obs
                            summary={**scenario,"array_prefix":key,**metrics,
                                     "dust_source_nonphysical_pixels":int(np.count_nonzero(
                                         (emission[...,0]<0)|(np.linalg.norm(emission[...,1:],axis=-1)>emission[...,0]))),
                                     "replicates":per_seed,
                                     "pilot_precision":rejection_precision(per_seed,target_halfwidth_pp=controls.get("confirmation",{}).get("rejection_halfwidth_pp",.1))}
                            if "confirmation" in controls:
                                from dustphysics.cloud_acquisition import confirmation_precision_met
                                summary["confirmation_precision_met"]=confirmation_precision_met(summary["pilot_precision"],controls["confirmation"])
                            condition["cloud_cases"].append(summary)
                            print(json.dumps({"objective":"cloud","radiation_component":report["radiation_component"],"view":view["name"],"wavelength_m":wavelength,
                                "loading":case,"illumination":kind,**{k:v for k,v in summary.items() if k!="replicates"}},
                                allow_nan=False),flush=True)
                        report["views"].append(condition)
                        checkpoint()
                    continue
                # Target-originated transport is independent of illumination.
                # Reuse each paired target render across all solar geometries.
                target_sum=None
                scene=build_scene(model,illumination=None,emit=True)
                for seed in seeds:
                    target_image=render_stokes(scene,seed=seed,spp=band["spp"])
                    arrays[f"{case_prefix}_seed{seed}_target"]=target_image
                    if target_sum is None:
                        target_sum=target_image.copy()
                    else:
                        target_sum+=target_image
                mean_target=target_sum/len(seeds)
                for si,illumination in enumerate(illuminations):
                    background_sum=None
                    kind="equilibrium_boundary" if thermal else f"sun{si}"
                    condition={**result,"illumination":illumination,
                               "background_array_prefix":f"{case_prefix}_{kind}",
                               "replicates":[],"ensemble_mean":[]}
                    scene=build_scene(model,illumination=illumination,emit=thermal,equilibrium=thermal)
                    for seed in seeds:
                        target_image=arrays.read(f"{case_prefix}_seed{seed}_target")
                        background=render_stokes(scene,seed=seed,spp=band["spp"])
                        arrays[f"{case_prefix}_{kind}_seed{seed}_background"]=background
                        if background_sum is None:
                            background_sum=background.copy()
                        else:
                            background_sum+=background
                        for scenario in scenarios:
                            metrics,_=metrics_for(background,target_image,clean_image,scenario,wavelength)
                            condition["replicates"].append({"seed":seed,**scenario,**metrics})
                    # Evaluate nonlinear metrics on ensemble-averaged radiance,
                    # not just the average of noisy per-seed metric estimates.
                    mean_background=background_sum/len(seeds)
                    for ci,scenario in enumerate(scenarios):
                        metrics,emitted=metrics_for(mean_background,mean_target,clean_image,scenario,wavelength)
                        if emitted is not None:
                            arrays[f"{case_prefix}_thermal{ci}_dust_emitted_mean"]=emitted
                        replicates=[row for row in condition["replicates"]
                                    if all(row[key]==value for key,value in scenario.items())]
                        for angle_index,analyzer in enumerate(metrics["analyzers"]):
                            for key in ("fixed_gain","dual_gain","dual_separation_squared_increment_per_exposure_scale"):
                                values=[row["analyzers"][angle_index][key] for row in replicates]
                                valid=[value for value in values if value is not None]
                                analyzer[f"{key}_replicate_range"]=[min(valid),max(valid)] if valid else None
                        summary={**scenario,**metrics}
                        condition["ensemble_mean"].append(summary)
                        print(json.dumps({"view":view["name"],"wavelength_m":wavelength,
                                          "mode":mode,"profile":profile,"loading_factor":case["factor"],"tau":condition["central_sightline_tau"],
                                          "illumination":None if thermal else illumination["name"],"replicate_count":len(seeds),
                                          **summary},allow_nan=False),flush=True)
                    report["views"].append(condition)
                    # Retain each completed condition before a later dense case can time out.
                    checkpoint()
    arrays.finish()
    report["complete"]=True
    (output/"report.partial.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    (output/"report.partial.json").replace(output/"report.json")
