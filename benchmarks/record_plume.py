"""Record audited plume states and existing native camera images in Rerun.

This is a read-only visualization adapter, not a renderer or simulation.
Use the explicitly reviewed Rerun SDK 0.26.2 in the existing optics runtime.
"""
import argparse
from collections import defaultdict
from importlib.metadata import version
import json
from math import isfinite, radians, tan
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np

from benchmarks.vehicle_sightlines import iter_audited_vehicle
from dustphysics.stokes_archive import load_stokes_frame
from scripts.source_acquisition import inspect_archive_file, read_bounded_file, sha256_file

RERUN_VERSION="0.26.2"


def camera_projection(view, imaging):
    """Convert the existing perspective camera to Rerun right/down/forward."""
    origin=np.asarray(view["camera_m"],dtype=float)
    target=np.asarray(view["target_m"],dtype=float)
    up=np.asarray(imaging["camera_up"],dtype=float)
    width,height=imaging["film_width"],imaging["film_height"]
    fov=imaging["horizontal_fov_deg"]
    if (any(v.shape!=(3,) or not np.isfinite(v).all() for v in (origin,target,up))
            or any(type(n) is not int or n<1 for n in (width,height))
            or not isfinite(fov) or not 0<fov<180):
        raise ValueError("Invalid native camera geometry")
    forward=target-origin
    norm=np.linalg.norm(forward)
    if norm==0 or not np.isfinite(norm):
        raise ValueError("Camera direction must be nonzero")
    forward/=norm
    right=np.cross(forward,up)
    norm=np.linalg.norm(right)
    if norm==0 or not np.isfinite(norm):
        raise ValueError("Camera up must not be parallel to its direction")
    right/=norm
    down=np.cross(forward,right)
    rotation=np.column_stack((right,down,forward))
    focal=width/(2*tan(radians(fov)/2))
    return origin,rotation,focal,(width,height)


def matching_inventory(report, details, audit_digest):
    """Exact state identity, never nearest-frame matching or label guessing."""
    snapshot=report["snapshot"]
    if (snapshot["mass_audit_sha256"]!=audit_digest
            or snapshot["inventory"]!=details):
        raise ValueError("Camera evidence does not match the audited plume state")


def load_camera_reports(paths, *, max_archive_bytes):
    """Index complete, actual-loading cloud reports by physical timestamp."""
    grouped=defaultdict(list)
    seen=set()
    for directory in paths:
        directory=Path(directory)
        report=json.loads(read_bounded_file(directory/"report.json",max_bytes=16*1024**2))
        if report.get("complete") is not True or report.get("objective")!="cloud":
            raise ValueError("Require complete native cloud camera evidence")
        time=report["snapshot"]["inventory"]["time_s"]
        identity=(time,report["profile"],report["mode"],report["wavelength_nm"])
        if identity in seen or not isfinite(time):
            raise ValueError("Duplicate or invalid camera evidence identity")
        seen.add(identity)
        archive=directory/"stokes.npz"
        inspect_archive_file(archive,max_archive_bytes=max_archive_bytes,
                             max_uncompressed_bytes=max_archive_bytes)
        if not any(v["loading"]["factor"]==1. for v in report["views"]):
            raise ValueError("Require actual-loading camera evidence")
        grouped[time].append((report,archive))
    return grouped


def log_camera_geometry(rr, entity, view, imaging):
    origin,rotation,focal,(width,height)=camera_projection(view,imaging)
    rr.log(entity,rr.Transform3D(translation=origin,mat3x3=rotation))
    rr.log(entity,rr.Pinhole(width=width,height=height,focal_length=focal,
                             principal_point=[width/2,height/2],
                             camera_xyz=rr.ViewCoordinates.RDF))


def log_camera_report(rr, report, archive, *, max_frame_bytes):
    imaging=report["configuration"]["imaging"]
    shape=(imaging["film_height"],imaging["film_width"],4)
    # Report indices avoid arbitrary path characters in native labels. Profile
    # identity stays stable across physical snapshots with matched config.
    stem=f'world/acquisition/{report["mode"]}/{report["profile"]}/{report["wavelength_nm"]}nm'
    count=0
    with ZipFile(archive) as data:
        for index,condition in enumerate(report["views"]):
            if condition["loading"]["factor"]!=1.:
                continue
            for case_index,case in enumerate(condition["cloud_cases"]):
                path=f"{stem}/condition_{index}/case_{case_index}"
                log_camera_geometry(rr,path,condition["view"],imaging)
                rr.log(path+"/metadata",rr.TextDocument(json.dumps(
                    {"view":condition["view"],"case":case["name"],
                     "illumination":condition.get("illumination"),
                     "radiance_units":report["radiance_units"],
                     "radiation_component":report["radiation_component"],
                     "central_sightline_tau":condition["central_sightline_tau"],
                     "wavelength_nm":report["wavelength_nm"],
                     "source_sha256":report["snapshot"]["inventory"]["snapshot_sha256"]},
                    indent=2)))
                for component in ("observed","clean","dust_source"):
                    raw=load_stokes_frame(data,case["array_prefix"]+"_"+component,
                                          shape=shape,max_frame_bytes=max_frame_bytes)
                    # Raw data stays authoritative in the native archive; the
                    # float32 camera preview must not overflow or hide signs.
                    preview=raw[...,0].astype(np.float32)
                    if not np.isfinite(preview).all():
                        raise ValueError("Radiance outside viewer float32 range")
                    rr.log(path+"/"+component,rr.Image(preview,color_model="l"))
                    rr.log(path+"/"+component+"_stokes",rr.Tensor(raw))
                count+=1
    return count


def record(args):
    if version("rerun-sdk")!=RERUN_VERSION:
        raise RuntimeError("Require reviewed rerun-sdk "+RERUN_VERSION)
    import rerun as rr
    if args.output.suffix!=".rrd" or args.output.exists():
        raise ValueError("Require a new .rrd recording")
    if min(args.max_archive_bytes,args.max_frame_bytes,args.max_points)<1:
        raise ValueError("Require positive viewer resource limits")
    if not isfinite(args.parcel_display_radius_m) or args.parcel_display_radius_m<=0:
        raise ValueError("Require explicit positive parcel glyph radius")
    reports=load_camera_reports(args.evidence,max_archive_bytes=args.max_archive_bytes)
    digest=sha256_file(args.mass_audit)
    config=json.loads(read_bounded_file(args.config,max_bytes=16*1024**2))
    # Use the existing audited native snapshot iterator once, including the
    # exact physical-state timestamp offset. Never load the full series.
    source=SimpleNamespace(artifact=args.artifact,snapshot=None,time_s=None,
                           native_log=None,mass_audit=args.mass_audit)
    partial=args.output.with_name(args.output.stem+".partial.rrd")
    if partial.exists():
        raise ValueError("Existing partial recording; choose a new output")
    rr.init("DustPhysics plume")
    rr.save(str(partial),default_blueprint=None)
    rr.log("world",rr.ViewCoordinates.RIGHT_HAND_Z_UP,static=True)
    rr.log("world/description",rr.TextDocument(
        "Audited native computational parcels; glyphs are not physical grain sizes. "
        "Camera panels contain archived monochromatic radiance, not RGB or band-integrated LWIR. "
        "Missing images are explicitly cleared at each frame."),static=True)
    for index,view in enumerate(config["views"]):
        log_camera_geometry(rr,f"world/configured_cameras/{index}",view,config["imaging"])
    frames=images=0
    try:
        for parcels,details in iter_audited_vehicle(source):
            if len(parcels)>args.max_points:
                raise ValueError("Parcel display budget exceeded; no silent decimation")
            time=details["time_s"]
            rr.set_time("physical_time",duration=time)
            positions=np.asarray([p.position_m for p in parcels],dtype=np.float32).reshape(-1,3)
            rr.log("world/plume/parcels",rr.Points3D(positions,
                    radii=args.parcel_display_radius_m,colors=[183,151,106]))
            rr.log("world/plume/diameter_m",rr.Tensor(np.asarray([p.diameter_m for p in parcels])))
            rr.log("world/plume/velocity_m_s",rr.Tensor(np.asarray(
                [p.velocity_m_s for p in parcels]).reshape(-1,3)))
            rr.log("world/plume/multiplicity",rr.Tensor(np.asarray([p.multiplicity for p in parcels])))
            rr.log("world/plume/inventory",rr.TextDocument(json.dumps(details,indent=2)))
            # Rerun is latest-at by default: clearing avoids displaying a
            # previous snapshot's imagery alongside this physical state.
            rr.log("world/acquisition",rr.Clear(recursive=True))
            current=reports.pop(time,[])
            for report,archive in current:
                matching_inventory(report,details,digest)
                if report["configuration"]["views"]!=config["views"]:
                    raise ValueError("Camera evidence has different configured poses")
                images+=log_camera_report(rr,report,archive,max_frame_bytes=args.max_frame_bytes)
            rr.log("world/camera_status",rr.TextDocument(
                f"{len(current)} matching native acquisition reports" if current else
                "Camera imagery unavailable at this physical time"))
            frames+=1
        if reports:
            raise ValueError("Camera evidence contains unmatched physical times")
        if not frames:
            raise ValueError("No audited native snapshots")
        rr.flush()
    finally:
        rr.disconnect()
    partial.replace(args.output)
    return {"frames":frames,"camera_cases":images,"recording_bytes":args.output.stat().st_size}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("artifact","mass-audit","config","output"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--evidence",type=Path,action="append",default=[])
    p.add_argument("--max-archive-bytes",type=int,required=True)
    p.add_argument("--max-frame-bytes",type=int,required=True)
    p.add_argument("--max-points",type=int,required=True)
    p.add_argument("--parcel-display-radius-m",type=float,required=True)
    print(json.dumps(record(p.parse_args())))


if __name__=="__main__":
    main()
