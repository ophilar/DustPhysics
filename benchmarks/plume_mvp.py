"""Bounded end-to-end preview using the existing audited native renderers.

Default renders the final native state in both bands and records the whole
physical timeline. --all-frames renders every positive-time state, subject
to the same explicit aggregate budgets. No second solver or generated assets.
"""
import argparse
import json
from decimal import Decimal
from math import isfinite
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

from benchmarks.vehicle_sightlines import iter_audited_vehicle, _run_audited
from benchmarks.cloud_band_integration import run as integrate_band
from benchmarks.record_plume import record

PROFILE="cloud_broad_mvp_preview"


def selected_labels(series, labels, all_frames):
    available=[row["snapshot_label_s"] for row in series]
    if not available or len(set(available))!=len(available):
        raise ValueError("Require unique native output labels")
    if all_frames:
        return set(available)
    chosen=available[-1:] if not labels else [float(label) for label in labels]
    if len(set(chosen))!=len(chosen) or not set(chosen)<=set(available):
        raise ValueError("Select distinct actual native output labels")
    return set(chosen)


def run(args):
    if min(args.max_primary_samples,args.max_raw_array_bytes,
           args.max_archive_bytes,args.max_frame_bytes,args.max_points,args.max_voxels)<1:
        raise ValueError("Require positive resource budgets")
    if not all(isfinite(v) and v>0 for v in
               (args.rgb_white,args.density_alpha_reference,args.parcel_display_radius_m)):
        raise ValueError("Require positive display parameters")
    def native_args():
        return SimpleNamespace(artifact=args.artifact,snapshot=None,time_s=None,
                               native_log=None,mass_audit=args.mass_audit)
    start=perf_counter()
    series=[]
    source=native_args()
    # One audit of the complete native state series. Keep only final parcels
    # and small immutable inventory records; no O(frames²) full-series loads.
    for reference_moving,details in iter_audited_vehicle(source):
        series.append(details)
    labels=selected_labels(series,args.label,args.all_frames)
    if len(labels)>args.max_frames:
        raise ValueError("Preview frame budget exceeded")
    args.output.mkdir()
    remaining={"primary_samples":args.max_primary_samples,
               "raw_array_bytes":args.max_raw_array_bytes}
    reports=[]
    timings=[]
    # Exact sphere/phase keys include material, wavelength, radius and
    # angular settings. Reuse the bounded host cache across modes/frames;
    # native scene objects remain local to an acquisition.
    from dustphysics.scattering import MiePreparation
    preparation=MiePreparation(max_entries=4096)
    replay_source=source
    if labels=={series[-1]["snapshot_label_s"]}:
        stream=iter([(reference_moving,series[-1])])
    else:
        replay_source=native_args()
        stream=iter_audited_vehicle(replay_source)
    for moving,details in stream:
        if replay_source.audit_identity!=source.audit_identity:
            raise ValueError("Native mass/count evidence changed since series audit")
        label=details["snapshot_label_s"]
        if label not in labels:
            continue
        if details!=next(row for row in series if row["snapshot_label_s"]==label):
            raise ValueError("Native snapshot changed since series audit")
        directory=args.output/f"t{label:g}"
        directory.mkdir()
        for mode in ("visible","thermal"):
            root=directory/mode
            root.mkdir()
            native=root/"wavelengths"
            acquisition=SimpleNamespace(
                artifact=args.artifact, snapshot_label_s=label,time_s=details["time_s"],
                mass_audit=args.mass_audit,audit_identity=source.audit_identity,
                config=args.config,shortwave=args.shortwave,
                longwave=args.longwave,output=root/"sightlines.json",imaging_output=native,
                imaging_mode=mode,imaging_profile=PROFILE,imaging_all_wavelengths=True,
                imaging_variant=args.variant,imaging_wheel=args.wheel,
                imaging_wheel_sha256=args.wheel_sha256)
            t=perf_counter()
            usage=_run_audited(acquisition,moving,series,reference_moving,
                                resource_budget=remaining,preparation=preparation)
            for key,value in usage.items():
                remaining[key]-=value
            band=root/"band"
            integrate_band(native,band,mode,PROFILE,max_archive_bytes=args.max_archive_bytes)
            reports.append(band)
            timings.append({"snapshot_label_s":label,"physical_time_s":details["time_s"],
                            "mode":mode,"seconds":perf_counter()-t,**usage})
            print(json.dumps(timings[-1]),flush=True)
    if len(reports)!=2*len(labels):
        raise ValueError("Incomplete requested camera timeline")
    viewer=SimpleNamespace(artifact=args.artifact,mass_audit=args.mass_audit,
        config=args.config,output=args.output/"plume.rrd",evidence=reports,
        expected_audit_identity=source.audit_identity,
        max_archive_bytes=args.max_archive_bytes,max_frame_bytes=args.max_frame_bytes,
        max_points=args.max_points,max_voxels=args.max_voxels,
        parcel_display_radius_m=args.parcel_display_radius_m,
        density_alpha_reference=args.density_alpha_reference,rgb_white=args.rgb_white)
    result=record(viewer)
    receipt={"scope":"native coarse preview, not converged or calibrated",
             "variant":args.variant,"profile":PROFILE,"camera_frames":len(labels),
             "acquisition":timings,"remaining_estimated_budget":remaining,
             "elapsed_seconds":perf_counter()-start,"optical_cache":preparation.diagnostics(),**result}
    (args.output/"preview-report.json").write_text(json.dumps(receipt,indent=2,allow_nan=False))
    return receipt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("artifact","mass-audit","config","shortwave","longwave","output"):
        p.add_argument("--"+name,type=Path,required=True)
    times=p.add_mutually_exclusive_group()
    times.add_argument("--label",type=Decimal,action="append")
    times.add_argument("--all-frames",action="store_true")
    p.add_argument("--max-frames",type=int,default=12)
    p.add_argument("--max-primary-samples",type=int,required=True)
    p.add_argument("--max-raw-array-bytes",type=int,required=True)
    p.add_argument("--max-archive-bytes",type=int,default=268435456)
    p.add_argument("--max-frame-bytes",type=int,default=16777216)
    p.add_argument("--max-points",type=int,default=1000000)
    p.add_argument("--max-voxels",type=int,default=100000)
    p.add_argument("--parcel-display-radius-m",type=float,default=.02)
    p.add_argument("--density-alpha-reference",type=float,default=1e-8)
    p.add_argument("--rgb-white",type=float,required=True)
    p.add_argument("--variant",choices=("scalar_mono_polarized","cuda_mono_polarized"),
                   default="scalar_mono_polarized")
    p.add_argument("--wheel",type=Path)
    p.add_argument("--wheel-sha256")
    print(json.dumps(run(p.parse_args()),indent=2))


if __name__=="__main__":
    main()
