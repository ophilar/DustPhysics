"""Evaluate explicit camera-to-target sightlines through a native dust snapshot.

Reuses existing VTK parcel reader, spatial Mie optical coupling, material
provenance and native VTK voxel intersections. This is direct transmission
only, not a polarized image or a verified vehicle-wake measurement.
"""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
from math import fsum, pi, isclose
from decimal import Decimal
from pathlib import Path

from benchmarks.foam_pulse_optics import spectrum, snapshot_paths
from dustphysics.coupling import UniformGrid, read_foam_cloud_with_density, spatial_optics
from dustphysics.transport import direct_spectral_sightline


def resolve_snapshot(args):
    requested=getattr(args,"artifact_time_label_s",None)
    if args.artifact is None and requested is not None:
        raise ValueError("Artifact time labels require a native replay artifact")
    if args.artifact is not None:
        if args.snapshot is not None or args.time_s is not None or args.native_log is not None:
            raise ValueError("Artifact and explicit snapshot inputs are mutually exclusive")
        source=json.loads((args.artifact/"dust-source.json").read_text())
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


def audited_snapshot(path, label, time, state, native_counts):
    parcels,rhos=read_foam_cloud_with_density(path)
    moving,moving_rhos=read_foam_cloud_with_density(path,moving_only=True)
    def mass(ps,ds):
        return fsum(p.multiplicity*pi/6*p.diameter_m**3*rho for p,rho in zip(ps,ds))
    exported=mass(parcels,rhos)
    airborne=mass(moving,moving_rhos)
    inventories = {"airborne":(airborne,state["suspended_kg"]),
                   "total":(exported,state["suspended_kg"]+state["deposited_kg"]),
                   "deposited":(exported-airborne,state["deposited_kg"])}
    counts = {"total":len(parcels),"airborne":len(moving),
              "deposited":len(parcels)-len(moving)}
    details={"time_s":time,"snapshot_label_s":label,
             "snapshot_sha256":sha256(path.read_bytes()).hexdigest(),
             "parcel_counts":counts,"native_parcel_counts":native_counts,
             "inventory":{name:{"export_kg":actual,"native_kg":expected,
                                 "residual_kg":actual-expected,
                                 "passed":isclose(actual,expected,rel_tol=1e-4,abs_tol=5e-12)}
                          for name,(actual,expected) in inventories.items()}}
    print(json.dumps(details,allow_nan=False),flush=True)
    if counts!=native_counts or not all(item["passed"] for item in details["inventory"].values()):
        raise ValueError("Snapshot inventory disagrees with audited native mass/counts")
    return moving,details


def load_audited_vehicle(args):
    """Shared, source-aligned mass/count gate for sightlines and rendering."""
    resolve_snapshot(args)
    audit=json.loads(args.mass_audit.read_text())
    if not audit["passed"] or audit["scope"]!="vehicle retained-stick inventory, rounded native log counters" or audit["source_sha256"]!=sha256(args.native_log.read_bytes()).hexdigest():
        raise ValueError("Require passed mass audit for this exact native log")
    states={s["time_s"]:s for s in audit["states"]}
    counts={s["time_s"]:{k:v for k,v in s.items() if k!="time_s"} for s in audit["parcel_counts"]}
    series=[]
    selected=None
    for label,time,path in args.snapshot_series:
        moving,details=audited_snapshot(path,label,time,states[time],counts[time])
        series.append(details)
        if label==args.snapshot_label_s and time==args.time_s:
            selected=moving
    if selected is None:
        raise ValueError("Selected native snapshot was not audited")
    return selected,series


def run(args):
    moving,series=load_audited_vehicle(args)
    reference=series[-1]
    selected, = (item for item in series if item["snapshot_label_s"]==args.snapshot_label_s
                  and item["time_s"]==args.time_s)
    reference_moving=moving
    if selected!=reference:
        # Earlier frames retain the final-frame loading reference, not a
        # newly normalized optical depth that would erase time evolution.
        reference_path=args.snapshot_series[-1][2]
        if sha256(reference_path.read_bytes()).hexdigest()!=reference["snapshot_sha256"]:
            raise ValueError("Final loading-reference snapshot changed after audit")
        reference_moving,_=read_foam_cloud_with_density(reference_path,moving_only=True)
    config=json.loads(args.config.read_text())
    samples,provenance=spectrum(args.shortwave,args.longwave)
    def sightlines(parcels, grid, views):
        cells=spatial_optics(parcels,grid,samples)
        rays=[]
        for view in views:
            if any(v["name"]==view["name"] for v in rays):
                raise ValueError("Duplicate named sightline")
            ray=direct_spectral_sightline(grid,cells,[s.wavelength_m for s in samples],
                                         view["camera_m"],view["target_m"])
            rays.append({**view,**ray})
        if not rays:
            raise ValueError("Require explicit camera/target coordinates")
        return cells,rays
    reference_grid=UniformGrid(**config["grid"])
    cells,reference_rays=sightlines(reference_moving,reference_grid,config["views"])
    if args.imaging_output is not None:
        from benchmarks.vehicle_imaging import acquisition_profile
        config,controls=acquisition_profile(config,args.imaging_mode,args.imaging_profile)
    grid=UniformGrid(**config["grid"])
    if grid==reference_grid and selected==reference:
        rays=reference_rays
    else:
        cells,rays=sightlines(moving,grid,config["views"])
    report={"scope":"uncollided scene transmission only; no scattered radiance, thermal emission or polarization claim",
            "snapshot_sha256":selected["snapshot_sha256"],"snapshot_label_s":args.snapshot_label_s,
            "snapshot_inventory_series":series,"loading_reference_inventory":reference,
            "config":config,"material_provenance":provenance,
            "material":[asdict(s) for s in samples],
            "exported_mass_kg":selected["inventory"]["total"]["export_kg"],
            "airborne_mass_kg":selected["inventory"]["airborne"]["export_kg"],
            "deposited_mass_kg":selected["inventory"]["deposited"]["export_kg"],"time_s":args.time_s,
            "mass_audit_sha256":sha256(args.mass_audit.read_bytes()).hexdigest(),
            "occupied_cells":len(cells),"views":rays}
    with args.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps(rays,indent=2,allow_nan=False))
    if args.imaging_output is not None:
        from benchmarks.vehicle_imaging import render_vehicle_screen
        render_vehicle_screen(grid,moving,samples,config,args.imaging_output,
                              {"inventory":selected,"loading_reference_inventory":reference,"material_provenance":provenance,
                               "mass_audit_sha256":report["mass_audit_sha256"]},rays,
                              mode=args.imaging_mode,wavelength_nm=args.imaging_wavelength_nm,
                              profile=args.imaging_profile,reference_rays=reference_rays,variant=args.imaging_variant,
                              wheel=args.imaging_wheel,wheel_sha256=args.imaging_wheel_sha256)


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
    p.add_argument("--imaging-output",type=Path,help="Native Eradiate source-separated image evidence")
    p.add_argument("--imaging-mode",choices=("visible","thermal"))
    p.add_argument("--imaging-wavelength-nm",type=int)
    p.add_argument("--imaging-profile")
    from dustphysics.imaging import CPU_VARIANT, CUDA_VARIANT
    p.add_argument("--imaging-variant",choices=(CPU_VARIANT,CUDA_VARIANT),default=CPU_VARIANT)
    p.add_argument("--imaging-wheel",type=Path)
    p.add_argument("--imaging-wheel-sha256")
    args=p.parse_args()
    if args.imaging_output is not None and (args.imaging_mode is None or args.imaging_wavelength_nm is None or args.imaging_profile is None):
        p.error("Specify imaging mode, profile and one published wavelength for imaging output")
    run(args)
