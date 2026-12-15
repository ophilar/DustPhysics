"""Record audited plume states and existing native camera images in Rerun.

This is a read-only visualization adapter, not a renderer or simulation.
Use the explicitly reviewed Rerun SDK 0.46.1 in the existing optics runtime.
"""
import argparse
from collections import defaultdict
from importlib.metadata import version
import json
from math import isfinite, radians, tan
import re
from contextlib import contextmanager
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np

from benchmarks.vehicle_sightlines import iter_audited_vehicle
from dustphysics.coupling import UniformGrid, ParcelBins, cell_solid_volumes
from dustphysics.stokes_archive import load_stokes_frame
from dustphysics.volume_preview import density_preview, display_level
from scripts.source_acquisition import inspect_archive_file, read_bounded_file

RERUN_VERSION="0.46.1"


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
    """Index complete actual-loading monochromatic and integrated-band evidence."""
    grouped=defaultdict(list)
    seen=set()
    for directory in paths:
        directory=Path(directory)
        report=json.loads(read_bounded_file(directory/"report.json",max_bytes=16*1024**2))
        if report.get("objective")!="cloud":
            raise ValueError("Require native cloud camera evidence")
        if report["mode"] not in ("visible","thermal") or not re.fullmatch(r"[A-Za-z0-9_]+",report["profile"]):
            raise ValueError("Invalid acquisition mode or profile")
        band="conditions" in report
        if band:
            # The canonical band integrator writes report.json only after
            # finishing the archive. Require its complete response inventory.
            if "views" in report or "input_provenance" not in report:
                raise ValueError("Require completed canonical band integration")
            nodes=report["response"]["wavelengths_nm"]
            channels=report["response"]["channels"]
            if (len(nodes)<2 or any(b<=a for a,b in zip(nodes,nodes[1:]))
                    or channels!=(["R","G","B"] if report["mode"]=="visible" else ["LWIR"])):
                raise ValueError("Unsupported or incomplete camera response")
            cases=report["conditions"]
            if not cases or any([c["channel"] for c in case["channels"]]!=channels
                                or len(case["spectral_loading_factors"])!=len(nodes)
                                or any(f!=case["loading_factor"] for f in case["spectral_loading_factors"])
                                for case in cases):
                raise ValueError("Unmatched band channel/loading inventory")
            actual=any(case["loading_factor"]==1. for case in cases)
            archive=directory/"band_stokes.npz"
            tag="band"
        else:
            if report.get("complete") is not True:
                raise ValueError("Require complete monochromatic acquisition")
            actual=any(view["loading"]["factor"]==1. for view in report["views"])
            archive=directory/"stokes.npz"
            tag=report["wavelength_nm"]
        time=report["snapshot"]["inventory"]["time_s"]
        identity=(time,report["profile"],report["mode"],tag)
        if identity in seen or not isfinite(time):
            raise ValueError("Duplicate or invalid camera evidence identity")
        seen.add(identity)
        inspect_archive_file(archive,max_archive_bytes=max_archive_bytes,
                             max_uncompressed_bytes=max_archive_bytes)
        if not actual:
            raise ValueError("Require actual-loading camera evidence")
        grouped[time].append((report,archive))
    return grouped


def density_cell_volumes(parcels, grid, *, max_points):
    """Reuse canonical physical cell assignment and integrated solid volume."""
    bins=ParcelBins(parcels,grid,max_parcels=max_points)
    return cell_solid_volumes(bins.cells)


def log_density(rr, grid, solid_volumes, *, level, max_voxels, max_updates,
                alpha_reference):
    """Native ray-marched display, not physical radiative transfer.

    Level-zero populations from audited snapshots use the same projection
    as mixed-resolution dyadic fields. Keep reference and geometry fixed
    across a recording. Budget covers projection arrays, not viewer VRAM.
    """
    values,metadata=density_preview(grid,solid_volumes,level=level,
        reference_fraction=alpha_reference,max_bytes=10*max_voxels,
        max_updates=max_updates)
    path="world/plume/density"
    # Rerun 0.46.1 uses ZYX float16 and an origin at the minimum corner.
    # Fixed range and display-only optical depth keep frame colors comparable.
    rr.log(path,rr.Volume3D(values,voxel_size=metadata["voxel_size_m"],
        translation=metadata["origin_m"],value_range=[0.,1.],
        gamma=1.,optical_density=1.))
    rr.log(path+"/display",rr.TextDocument(json.dumps({
        **metadata,"level":level,"quantity":"represented solid volume / cell volume",
        "display_gamma":1.,"display_optical_density":1.})))
    return metadata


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
                    rr.log(path+"/"+component,rr.Image(preview,color_model="L"))
                    rr.log(path+"/"+component+"_stokes",rr.Tensor(raw))
                count+=1
    return count


def log_band_report(rr, report, archive, *, max_frame_bytes, rgb_white):
    """Replay existing energy-integrated channels without spectral recomputation."""
    imaging=report["configuration"]["imaging"]
    shape=(imaging["film_height"],imaging["film_width"],4)
    visible=report["mode"]=="visible"
    if visible and (rgb_white is None or not isfinite(rgb_white) or rgb_white<=0):
        raise ValueError("Require positive fixed --rgb-white for RGB band preview")
    stem=f'world/acquisition/{report["mode"]}/{report["profile"]}/band'
    count=0
    with ZipFile(archive) as data:
        for index,case in enumerate(report["conditions"]):
            if case["loading_factor"]!=1.:
                continue
            path=f"{stem}/condition_{index}"
            log_camera_geometry(rr,path,case["view"],imaging)
            rr.log(path+"/metadata",rr.TextDocument(json.dumps({
                "view":case["view"],"scenario":case["scenario"],
                "illumination":case["illumination"],"response":report["response"],
                "radiance_units":report["radiance_units"],
                "radiation_component":report["radiation_component"],
                "rgb_white":rgb_white if visible else None,
                "spectral_tau":case["spectral_tau"],
                "source_sha256":report["snapshot"]["inventory"]["snapshot_sha256"]},indent=2)))
            for component in ("observed","clean","dust_source"):
                intensities=[]
                for channel in case["channels"]:
                    raw=load_stokes_frame(data,channel["array_prefix"]+"_"+component,
                                          shape=shape,max_frame_bytes=max_frame_bytes)
                    intensities.append(raw[...,0].copy())
                    rr.log(f"{path}/{component}_{channel['channel']}_stokes",rr.Tensor(raw))
                if visible:
                    # One explicitly supplied white level for all frames and
                    # channels. Preserve signed raw Stokes separately.
                    image=np.stack(intensities,axis=-1)
                    display=np.rint(255*np.clip(image/rgb_white,0,1)).astype(np.uint8)
                    rr.log(path+"/"+component,rr.Image(display,color_model="RGB"))
                else:
                    image=intensities[0].astype(np.float32)
                    if not np.isfinite(image).all():
                        raise ValueError("Band radiance outside viewer float32 range")
                    rr.log(path+"/"+component,rr.Image(image,color_model="L"))
            count+=1
    return count


@contextmanager
def recording_file(rr, output):
    """Publish a completed recording once; discard only our private staging file."""
    output=Path(output)
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(prefix='.plume-recording-',dir=output.parent) as directory:
        partial=Path(directory)/'recording.rrd'
        rr.init('dustphysics-plume',strict=True)
        try:
            rr.save(str(partial),default_blueprint=None)
            yield
            rr.get_global_data_recording().flush()
        finally:
            rr.disconnect()
        if not partial.is_file() or not partial.stat().st_size:
            raise ValueError('Empty native recording')
        os.link(partial,output)


def record(args):
    if version("rerun-sdk")!=RERUN_VERSION:
        raise RuntimeError("Require reviewed rerun-sdk "+RERUN_VERSION)
    import rerun as rr
    if args.output.suffix!=".rrd" or args.output.exists():
        raise ValueError("Require a new .rrd recording")
    if min(args.max_archive_bytes,args.max_frame_bytes,args.max_points,args.max_voxels)<1:
        raise ValueError("Require positive viewer resource limits")
    if not isfinite(args.parcel_display_radius_m) or args.parcel_display_radius_m<=0:
        raise ValueError("Require explicit positive parcel glyph radius")
    reports=load_camera_reports(args.evidence,max_archive_bytes=args.max_archive_bytes)
    config=json.loads(read_bounded_file(args.config,max_bytes=16*1024**2))
    grid=UniformGrid(**config["grid"])
    level=display_level(grid,max_voxels=args.max_voxels)
    if not isfinite(args.density_alpha_reference) or not 0<args.density_alpha_reference<=1:
        raise ValueError("Require density display reference in (0,1]")
    # Use the existing audited native snapshot iterator once, including the
    # exact physical-state timestamp offset. Never load the full series.
    source=SimpleNamespace(artifact=args.artifact,snapshot=None,time_s=None,
                           native_log=None,mass_audit=args.mass_audit,
                           require_temperature=getattr(args,"require_temperature",False))
    frames=images=0
    with recording_file(rr,args.output):
        rr.log("world",rr.ViewCoordinates.RIGHT_HAND_Z_UP,static=True)
        rr.log("world/description",rr.TextDocument(
            "Audited native computational parcels; glyphs are not physical grain sizes. "
            "Camera panels contain archived monochromatic or integrated-band radiance; RGB is a linear response preview. "
            "Missing images are explicitly cleared at each frame."),static=True)
        for index,view in enumerate(config["views"]):
            log_camera_geometry(rr,f"world/configured_cameras/{index}",view,config["imaging"])
        for parcels,details in iter_audited_vehicle(source):
            digest,native_log_digest=source.audit_identity
            expected=getattr(args,"expected_audit_identity",None)
            if expected is not None and source.audit_identity!=expected:
                raise ValueError("Native evidence differs from the audited preview")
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
            if getattr(args,"require_temperature",False):
                rr.log("world/plume/temperature_k",rr.Tensor(np.asarray([p.temperature_k for p in parcels],dtype=float)))
            rr.log("world/plume/inventory",rr.TextDocument(json.dumps(details,indent=2)))
            hierarchy_digest=None
            if getattr(args,"hierarchy_directory",None) is not None:
                from benchmarks.hierarchy_replay import read_audited_field
                path=args.hierarchy_directory/(details["snapshot_sha256"]+".json")
                field=read_audited_field(path,grid,details,digest,parcels=parcels,
                    native_log_sha256=native_log_digest,max_bytes=args.max_hierarchy_bytes)
                volumes=field["volumes"]
                hierarchy_digest=field["receipt"]["field_sha256"]
                del field
                updates=args.max_hierarchy_updates
            else:
                volumes={(0,cell):v for cell,v in density_cell_volumes(
                    parcels,grid,max_points=args.max_points).items()}
                updates=args.max_points
            log_density(rr,grid,volumes,
                        level=level,max_voxels=args.max_voxels,max_updates=updates,
                        alpha_reference=args.density_alpha_reference)
            rr.log("world/plume/reconstruction",rr.TextDocument(
                "Exact audited cell assignment" if hierarchy_digest is None else
                "Adaptive population archive SHA-256: "+hierarchy_digest))
            # Rerun is latest-at by default: clearing avoids displaying a
            # previous snapshot's imagery alongside this physical state.
            rr.log("world/acquisition",rr.Clear(recursive=True))
            current=reports.pop(time,[])
            for report,archive in current:
                matching_inventory(report,details,digest)
                if report.get("reconstruction",{}).get("field_sha256")!=hierarchy_digest:
                    raise ValueError("Camera and display reconstruction evidence differ")
                if report["configuration"]["views"]!=config["views"]:
                    raise ValueError("Camera evidence has different configured poses")
                if "conditions" in report:
                    images+=log_band_report(rr,report,archive,max_frame_bytes=args.max_frame_bytes,
                                            rgb_white=args.rgb_white)
                else:
                    images+=log_camera_report(rr,report,archive,max_frame_bytes=args.max_frame_bytes)
            rr.log("world/camera_status",rr.TextDocument(
                f"{len(current)} matching native acquisition reports" if current else
                "Camera imagery unavailable at this physical time"))
            frames+=1
        if reports:
            raise ValueError("Camera evidence contains unmatched physical times")
        if not frames:
            raise ValueError("No audited native snapshots")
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
    p.add_argument("--max-voxels",type=int,default=100000,
                   help="Maximum dense display cells; choose finest aligned dyadic level")
    p.add_argument("--density-alpha-reference",type=float,default=1e-8)
    p.add_argument("--rgb-white",type=float,help="Fixed linear RGB preview white in archived channel units")
    p.add_argument("--require-temperature",action="store_true",help="Require and replay native parcel T")
    p.add_argument("--hierarchy-directory",type=Path)
    p.add_argument("--max-hierarchy-bytes",type=int)
    p.add_argument("--max-hierarchy-updates",type=int)
    args=p.parse_args()
    fields=(args.hierarchy_directory,args.max_hierarchy_bytes,args.max_hierarchy_updates)
    if any(x is not None for x in fields) and (not all(x is not None for x in fields)
            or args.max_hierarchy_bytes<1 or args.max_hierarchy_updates<1):
        p.error("Hierarchy preview requires directory and positive file/update budgets")
    print(json.dumps(record(args)))


if __name__=="__main__":
    main()
