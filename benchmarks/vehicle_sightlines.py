"""Evaluate explicit camera-to-target sightlines through a native dust snapshot.

Reuses existing VTK parcel reader, spatial Mie optical coupling, material
provenance and native VTK voxel intersections. This is direct transmission
only, not a polarized image or a verified vehicle-wake measurement.
"""
import argparse
from dataclasses import asdict
import json
from math import fsum, pi, isclose
from decimal import Decimal
from pathlib import Path

from benchmarks.foam_pulse_optics import spectrum, snapshot_paths
from dustphysics.coupling import UniformGrid, ParcelBins, read_foam_inventory, spatial_optics
from scripts.source_acquisition import read_bounded_file, sha256_file
from dustphysics.transport import direct_spectral_sightline


def resolve_snapshot(args):
    requested=getattr(args,"artifact_time_label_s",None)
    if args.artifact is None and requested is not None:
        raise ValueError("Artifact time labels require a native replay artifact")
    if args.artifact is not None:
        if args.snapshot is not None or args.time_s is not None or args.native_log is not None:
            raise ValueError("Artifact and explicit snapshot inputs are mutually exclusive")
        source=json.loads(read_bounded_file(args.artifact/"dust-source.json",max_bytes=1024**2))
        end=Decimal(str(source["end_time_s"]))
        step=Decimal(str(source["write_interval_s"]))
        dt=Decimal(str(source["delta_t_s"]))
        if dt<=0 or step<dt or end<=0 or end%step or step%dt:
            raise ValueError("Replay end must lie on the native write grid")
        times=[float(step*i) for i in range(0,int(end/step)+1)]
        paths=snapshot_paths(args.artifact,times)
        # The native functions solver advances the cloud in Time::run()
        # after foamRun writes fields. Noninitial exports carry the preceding
        # physical cloud state, not the subsequent log state at the file label.
        # This is explicit for the existing frozen-carrier function-object case.
        label=end if requested is None else Decimal(str(requested))
        if not label.is_finite() or label<=0 or label>end or label%step:
            raise ValueError("Select a positive native snapshot label on the write grid")
        args.snapshot_label_s=float(label)
        args.time_s=float(label-dt)
        args.snapshot=paths[args.snapshot_label_s]
        args.snapshot_series=[(float(step*i),float(step*i-dt),paths[float(step*i)])
                              for i in range(1,int(end/step)+1)]
        args.native_log=args.artifact/"log.foamRun"
    elif args.snapshot is None or args.time_s is None or args.native_log is None:
        raise ValueError("Require artifact or explicit snapshot, time and native log")
    else:
        args.snapshot_label_s=None
        args.snapshot_series=[(None,args.time_s,args.snapshot)]


def audited_snapshot(path, label, time, state, native_counts, *, require_temperature=False):
    parcels,rhos,flags=read_foam_inventory(path,require_temperature=True) if require_temperature else read_foam_inventory(path)
    moving=tuple(p for p,flag in zip(parcels,flags,strict=True) if flag==1)
    def mass(p,rho):
        return p.multiplicity*pi/6*p.diameter_m**3*rho
    exported=fsum(mass(p,rho) for p,rho in zip(parcels,rhos,strict=True))
    airborne=fsum(mass(p,rho) for p,rho,flag in zip(parcels,rhos,flags,strict=True) if flag==1)
    inventories = {"airborne":(airborne,state["suspended_kg"]),
                   "total":(exported,state["suspended_kg"]+state["deposited_kg"]),
                   "deposited":(exported-airborne,state["deposited_kg"])}
    counts = {"total":len(parcels),"airborne":len(moving),
              "deposited":len(parcels)-len(moving)}
    details={"time_s":time,"snapshot_label_s":label,
             "snapshot_sha256":sha256_file(path),
             "parcel_counts":counts,"native_parcel_counts":native_counts,
             "inventory":{name:{"export_kg":actual,"native_kg":expected,
                                 "residual_kg":actual-expected,
                                 "passed":isclose(actual,expected,rel_tol=1e-4,abs_tol=5e-12)}
                          for name,(actual,expected) in inventories.items()}}
    print(json.dumps(details,allow_nan=False),flush=True)
    if counts!=native_counts or not all(item["passed"] for item in details["inventory"].values()):
        raise ValueError("Snapshot inventory disagrees with audited native mass/counts")
    return moving,details


def iter_audited_vehicle(args):
    """Stream native states through the single existing mass/count gate."""
    resolve_snapshot(args)
    audit=json.loads(read_bounded_file(args.mass_audit,max_bytes=16*1024**2))
    if not audit["passed"] or audit["scope"]!="vehicle retained-stick inventory, rounded native log counters" or audit["source_sha256"]!=sha256_file(args.native_log):
        raise ValueError("Require passed mass audit for this exact native log")
    states={s["time_s"]:s for s in audit["states"]}
    counts={s["time_s"]:{k:v for k,v in s.items() if k!="time_s"} for s in audit["parcel_counts"]}
    for label,time,path in args.snapshot_series:
        if getattr(args,"require_temperature",False):
            yield audited_snapshot(path,label,time,states[time],counts[time],require_temperature=True)
        else:
            yield audited_snapshot(path,label,time,states[time],counts[time])


def load_audited_vehicle(args, *, include_reference=False):
    """Shared, source-aligned mass/count gate for sightlines and rendering."""
    series=[]
    selected=None
    for moving,details in iter_audited_vehicle(args):
        label,time=details["snapshot_label_s"],details["time_s"]
        series.append(details)
        if label==args.snapshot_label_s and time==args.time_s:
            selected=moving
    if selected is None:
        raise ValueError("Selected native snapshot was not audited")
    return (selected,series,moving) if include_reference else (selected,series)


def run(args):
    if args.imaging_output is not None:
        from benchmarks.foam_replay_plan import profile_controls
        config=json.loads(read_bounded_file(args.config,max_bytes=16*1024**2))
        args.require_temperature=bool(profile_controls(config,args.imaging_profile).get("native_temperature"))
    return _run_audited(args,*load_audited_vehicle(args,include_reference=True))


def _run_audited(args,moving,series,reference_moving,*,resource_budget=None,preparation=None):
    """Reuse an already audited state from the same native-series workflow."""
    reference=series[-1]
    selected, = (item for item in series if item["snapshot_label_s"]==args.snapshot_label_s
                  and item["time_s"]==args.time_s)
    if args.imaging_output is not None and args.imaging_profile.startswith("cloud_broad_"):
        if args.artifact is None:
            raise ValueError("Broad profiles require an audited native source artifact")
        source=json.loads(read_bounded_file(args.artifact/"dust-source.json",max_bytes=1024**2))
    else:
        source=None
    # The final reference was already read and audited in the same pass.
    config=json.loads(read_bounded_file(args.config,max_bytes=16*1024**2))
    if source is not None:
        from benchmarks.foam_replay_plan import admit_broad_population
        admit_broad_population(config,args.imaging_profile,source)
    response_path=getattr(args,"visible_response",None)
    step=getattr(args,"visible_step_nm",5)
    if (args.imaging_output is not None and args.imaging_mode=="visible"
            and args.imaging_profile.startswith("cloud_broad_") and response_path is None
            and not config["imaging"]["profiles"][args.imaging_profile].get("coarse_preview_response")):
        from benchmarks.foam_replay_plan import broad_visible_response
        response_path,step,_=broad_visible_response(config)
    if response_path is not None:
        response=json.loads(read_bounded_file(response_path,max_bytes=1024**2))
        if step not in (5,10,20):
            raise ValueError("Require 5, 10 or 20 nm visible spacing")
        response_indices=[i for i,w in enumerate(response["wavelengths_nm"]) if (w-400)%step==0]
        response={**response,"wavelengths_nm":[response["wavelengths_nm"][i] for i in response_indices],
                  "response":[response["response"][i] for i in response_indices],"sampling_step_nm":step}
        nodes=response["wavelengths_nm"]
        if 520 not in nodes or response["channels"]!=["R","G","B"] or len(response["response"])!=len(nodes):
            raise ValueError("Require RGB response on a grid including the 520 nm loading reference")
        config["imaging"]["visible"]["wavelengths_nm"]=nodes
        config["imaging"]["cloud"]["spectral_responses"]["visible"]={**response,"sha256":sha256_file(response_path)}
        samples,provenance=spectrum(args.shortwave,args.longwave,visible_nm=nodes)
    else:
        samples,provenance=spectrum(args.shortwave,args.longwave)
    solar_path=getattr(args,"ground_solar_reference",None)
    if solar_path is not None:
        from benchmarks.foam_replay_plan import profile_controls
        if args.imaging_mode!="visible" or not profile_controls(config,args.imaging_profile).get("ground_solar"):
            raise ValueError("Ground solar reference requires the visible ground-solar profile")
        from dustphysics.solar import ground_spectral_illumination
        solar=json.loads(read_bounded_file(solar_path,max_bytes=1024**2))
        albedo=getattr(args,"ground_albedo",None)
        if albedo is None:
            raise ValueError("Require explicit ground albedo")
        config["imaging"]["ground_solar"]={"source":solar["source"],"sha256":sha256_file(solar_path),
            "ground_albedo":albedo,"solar_zenith_deg":solar["solar_zenith_deg"],
            "nodes":ground_spectral_illumination(solar,config["imaging"]["visible"]["wavelengths_nm"],ground_albedo=albedo)}
    from dustphysics.scattering import MiePreparation
    # Bound the exact cache by distinct admitted diameters and spectral samples.
    # A 256-entry cache thrashes across cells for the broad visible population.
    diameters={parcel.diameter_m for parcel in reference_moving}
    diameters.update(parcel.diameter_m for parcel in moving)
    if preparation is None:
        preparation=MiePreparation.for_spectrum(len(diameters),len(samples))
    def sightlines(parcels, grid, views, *, hierarchical=False):
        if hierarchical:
            from dustphysics.coupling import hierarchical_optics
            cells=hierarchical_optics(parcels,grid,samples,solve=preparation.sphere)
        else:
            cells=spatial_optics(parcels,grid,samples,solve=preparation.sphere)
        rays=[]
        for view in views:
            if any(v["name"]==view["name"] for v in rays):
                raise ValueError("Duplicate named sightline")
            ray=direct_spectral_sightline(grid,cells,[s.wavelength_m for s in samples],
                                         view["camera_m"],view["target_m"],hierarchical=hierarchical)
            rays.append({**view,**ray})
        if not rays:
            raise ValueError("Require explicit camera/target coordinates")
        return len(cells),rays
    reference_grid=UniformGrid(**config["grid"])
    reference_bins=ParcelBins(reference_moving,reference_grid)
    occupied_cells,reference_rays=sightlines(reference_bins,reference_grid,config["views"])
    unresolved_config=config
    if args.imaging_output is not None:
        from benchmarks.vehicle_imaging import acquisition_profile
        config,controls=acquisition_profile(config,args.imaging_mode,args.imaging_profile)
    usage=None
    if resource_budget is not None:
        from benchmarks.vehicle_imaging import confirmation_resource_usage
        band=config["imaging"][args.imaging_mode]
        usage=confirmation_resource_usage(config,args.imaging_mode,args.imaging_profile,
            reference_rays,len(band["wavelengths_nm"]),len(band["seeds"]))
        if any(value>resource_budget[key] for key,value in usage.items()):
            raise ValueError(f"Preview acquisition exceeds remaining resource budget: {usage}")
    grid=UniformGrid(**config["grid"])
    if grid==reference_grid and selected==reference:
        rays=reference_rays
        bins=reference_bins
    else:
        bins=ParcelBins(moving,grid)
        occupied_cells,rays=sightlines(bins,grid,config["views"])
    del reference_bins,reference_moving,moving
    sparse_majorant_path=getattr(args,"imaging_sparse_majorant_config",None)
    sparse_majorant=(json.loads(read_bounded_file(sparse_majorant_path,max_bytes=1024**2))
                     if sparse_majorant_path is not None else None)
    reconstruction=None
    reconstruction_path=getattr(args,"imaging_reconstruction_config",None)
    reuse_path=getattr(args,"imaging_reuse_hierarchy",None)
    if reuse_path is not None:
        from benchmarks.hierarchy_replay import read_field,verify_population_conservation
        reconstruction=read_field(reuse_path,grid,selected,sha256_file(args.mass_audit),
            max_bytes=args.imaging_max_hierarchy_bytes,expected_sha256=args.imaging_hierarchy_sha256)
        thermal=bool(controls.get("native_temperature"))
        if (reconstruction["payload"]["native_log_sha256"]!=sha256_file(args.native_log)
                or reconstruction["payload"]["thermal"]!=thermal):
            raise ValueError("Reused hierarchy differs from native replay identity")
        verify_population_conservation((p for row in bins.cells.values() for p in row),
                                       reconstruction["leaves"],thermal)
    elif reconstruction_path is not None:
        from benchmarks.hierarchy_replay import prepare_audited_field,persist_field
        spec=json.loads(read_bounded_file(reconstruction_path,max_bytes=1024**2))
        reconstruction=prepare_audited_field(bins,grid,spec,args.imaging_fluid_mesh,
            inventory=selected,mass_audit_sha256=sha256_file(args.mass_audit),
            native_log_sha256=sha256_file(args.native_log),
            thermal=bool(controls.get("native_temperature")),
            transfer_budget=args.imaging_sparse_transfer_bytes)
        persist_field(reconstruction,args.imaging_hierarchy_dir)
    if reconstruction is not None:
        occupied_cells,rays=sightlines(reconstruction["counts"],grid,config["views"],hierarchical=True)
    report={"scope":"uncollided scene transmission only; no scattered radiance, thermal emission or polarization claim",
            "snapshot_sha256":selected["snapshot_sha256"],"snapshot_label_s":args.snapshot_label_s,
            "snapshot_inventory_series":series,"loading_reference_inventory":reference,
            "config":config,"material_provenance":provenance,
            "material":[asdict(s) for s in samples],
            "exported_mass_kg":selected["inventory"]["total"]["export_kg"],
            "airborne_mass_kg":selected["inventory"]["airborne"]["export_kg"],
            "deposited_mass_kg":selected["inventory"]["deposited"]["export_kg"],"time_s":args.time_s,
            "mass_audit_sha256":sha256_file(args.mass_audit),
            "occupied_cells":occupied_cells,"views":rays}
    if reconstruction is not None:
        report["reconstruction"]=reconstruction["receipt"]
    with args.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps(rays,indent=2,allow_nan=False))
    if args.imaging_output is not None:
        from benchmarks.vehicle_imaging import render_vehicle_screen
        wavelengths=(config["imaging"][args.imaging_mode]["wavelengths_nm"]
                     if getattr(args,"imaging_all_wavelengths",False) else [args.imaging_wavelength_nm])
        all_waves=getattr(args,"imaging_all_wavelengths",False)
        if all_waves:
            if "confirmation" in controls:
                wavelengths=controls["confirmation"]["wavelengths_nm"]
            elif "wavelength_nm" in controls:
                wavelengths=[controls["wavelength_nm"]]
        def render(resolved,name,wavelength,output):
            render_vehicle_screen(grid,bins,samples,resolved,output,
                                  {"inventory":selected,"loading_reference_inventory":reference,"material_provenance":provenance,
                                   "mass_audit_sha256":report["mass_audit_sha256"]},rays,
                                  mode=args.imaging_mode,wavelength_nm=wavelength,
                                  profile=name,reference_rays=reference_rays,variant=args.imaging_variant,
                                  wheel=args.imaging_wheel,wheel_sha256=args.imaging_wheel_sha256,preparation=preparation,
                                  sparse_transfer_budget=getattr(args,"imaging_sparse_transfer_bytes",None),
                                  reconstruction=reconstruction,sparse_majorant=sparse_majorant)
        progressive_path=getattr(args,"imaging_progressive_config",None)
        if progressive_path is not None:
            if resource_budget is not None:
                raise ValueError("Progressive acquisition owns its total budget; cannot nest another acquisition budget")
            from benchmarks.adaptive_cloud_plan import run_progressive
            options=json.loads(read_bounded_file(progressive_path,max_bytes=1024**2))
            result=run_progressive(unresolved_config,mode=args.imaging_mode,profile=args.imaging_profile,
                wavelengths=wavelengths,reference_rays=reference_rays,output=args.imaging_output,
                render=render,options=options)
            print(json.dumps(result,allow_nan=False),flush=True)
            if not result["precision_met"]:
                raise ArithmeticError("Fixed independent confirmation did not attain requested precision")
        else:
            if all_waves:
                args.imaging_output.mkdir()
            for wavelength in wavelengths:
                output=(args.imaging_output/str(wavelength)/"vehicle-imaging-evidence" if all_waves else args.imaging_output)
                if all_waves:
                    output.parent.mkdir()
                render(config,args.imaging_profile,wavelength,output)
        print(json.dumps({"optical_cache":preparation.diagnostics()}),flush=True)
    return usage


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("config","shortwave","longwave","output","mass-audit"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--artifact",type=Path)
    p.add_argument("--snapshot",type=Path)
    p.add_argument("--native-log",type=Path)
    p.add_argument("--time-s",type=float)
    p.add_argument("--artifact-time-label-s",type=Decimal,
                   help="Positive native output label; default final frame. All frames share the final-frame loading reference.")
    p.add_argument("--ground-solar-reference",type=Path)
    p.add_argument("--ground-albedo",type=float,help="Explicit Lambertian ground albedo for the ASTM closure")
    p.add_argument("--visible-step-nm",type=int,choices=(5,10,20),default=5)
    p.add_argument("--visible-response",type=Path,help="Explicit measured RGB response grid; defaults to historical coarse screen")
    p.add_argument("--imaging-output",type=Path,help="Native Eradiate source-separated image evidence")
    p.add_argument("--imaging-mode",choices=("visible","thermal"))
    wavelengths=p.add_mutually_exclusive_group()
    wavelengths.add_argument("--imaging-wavelength-nm",type=int)
    wavelengths.add_argument("--imaging-all-wavelengths",action="store_true",
                             help="Reuse the audited snapshot and sightlines for all nodes of one band/profile")
    p.add_argument("--imaging-profile")
    from dustphysics.imaging import CPU_VARIANT, CUDA_VARIANT
    p.add_argument("--imaging-variant",choices=(CPU_VARIANT,CUDA_VARIANT),default=CPU_VARIANT)
    p.add_argument("--imaging-wheel",type=Path)
    p.add_argument("--imaging-wheel-sha256")
    p.add_argument("--imaging-sparse-transfer-bytes",type=int,
                   help="Experimental exact level-zero sparse replay; total per-model native optical and phase transfer budget")
    p.add_argument("--imaging-progressive-config",type=Path,
                   help="Bounded independent pilot/confirmation precision and total resource budget")
    p.add_argument("--imaging-sparse-majorant-config",type=Path)
    p.add_argument("--imaging-reuse-hierarchy",type=Path)
    p.add_argument("--imaging-hierarchy-sha256")
    p.add_argument("--imaging-max-hierarchy-bytes",type=int)
    p.add_argument("--imaging-reconstruction-config",type=Path)
    p.add_argument("--imaging-fluid-mesh",type=Path)
    p.add_argument("--imaging-hierarchy-dir",type=Path,
                   help="Create-only population archive directory; share with record_plume")
    args=p.parse_args()
    if args.imaging_progressive_config is not None and args.imaging_output is None:
        p.error("Progressive acquisition requires imaging output")
    if args.imaging_sparse_majorant_config is not None and args.imaging_sparse_transfer_bytes is None:
        p.error("Sparse majorant config requires sparse transfer budget")
    fields=(args.imaging_reconstruction_config,args.imaging_fluid_mesh,args.imaging_hierarchy_dir)
    if any(x is not None for x in fields) and (not all(x is not None for x in fields)
            or args.imaging_sparse_transfer_bytes is None or args.imaging_output is None):
        p.error("Adaptive replay requires reconstruction config, audited fluid mesh, hierarchy directory and sparse budget")
    reuse=(args.imaging_reuse_hierarchy,args.imaging_hierarchy_sha256,args.imaging_max_hierarchy_bytes)
    if any(x is not None for x in reuse) and (not all(x is not None for x in reuse)
            or any(x is not None for x in fields) or args.imaging_sparse_transfer_bytes is None
            or args.imaging_output is None or args.imaging_max_hierarchy_bytes<1):
        p.error("Reuse requires archive, reviewed digest, positive file budget and sparse imaging; no new reconstruction inputs")
    if args.imaging_sparse_transfer_bytes is not None and (args.imaging_output is None
            or args.imaging_wheel is None or args.imaging_wheel_sha256 is None
            or args.imaging_sparse_transfer_bytes<1):
        p.error("Sparse replay requires imaging output, reviewed wheel and positive transfer budget")
    if args.imaging_output is not None and (args.imaging_mode is None or (args.imaging_wavelength_nm is None and not getattr(args,"imaging_all_wavelengths",False)) or args.imaging_profile is None):
        p.error("Specify imaging mode, profile and one wavelength or all wavelengths for imaging output")
    run(args)
