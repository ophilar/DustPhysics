"""Paired-seed equivalence screen for complete native cloud/target replays.

Compare the full raw Stokes arrays, never selected favorable pixels, and
require an upper confidence bound within a predeclared numerical margin.
This is a finite Monte Carlo statistical screen, not a certified error bound.
"""
import argparse
import json
import re
from collections import defaultdict
from hashlib import sha256
from math import isfinite, sqrt
from pathlib import Path
from zipfile import ZipFile
from dustphysics.stokes_archive import load_stokes_frame

import numpy as np
from scipy.stats import t

from dustphysics.imaging import CPU_VARIANT, CUDA_VARIANT
from benchmarks.vehicle_imaging import acquisition_conditions, acquisition_profile, acquisition_backend
from scripts.source_acquisition import read_bounded_file, inspect_archive_file, sha256_file

RAW = re.compile(r"(.+)_seed([0-9]+)_(raw|target|background|clean|emission)$")
MATCH_FIELDS = ("loading_model","loading_cases","scope","mode","profile",
                "radiation_component","reference_loading_rays","radiance_units",
                "snapshot","grid","configuration","packages","objective","wavelength_nm")


def condition_identity(report,axis="device"):
    """Match source, geometry and controls, excluding only varied diagnostics."""
    identity={key:report[key] for key in MATCH_FIELDS}
    if axis=="reconstruction":
        identity["loading_cases"]=[{k:v for k,v in case.items() if k!="max_cell_solid_fraction"}
                                   for case in identity["loading_cases"]]
    return identity


def raw_groups(names):
    groups = defaultdict(dict)
    for name in names:
        match = RAW.fullmatch(name)
        if match:
            prefix, seed, suffix = match.groups()
            group = groups[prefix+"_"+suffix]
            if int(seed) in group:
                raise ValueError("Duplicate seed in raw acquisition")
            group[int(seed)] = name
    if not groups:
        raise ValueError("No raw native Stokes acquisitions")
    return dict(groups)


def expected_groups(report):
    """Derive the entire planned experiment from configuration, not views."""
    config=report["configuration"]
    cloud,thermal,cases,illuminations,seeds=acquisition_conditions(
        config,report["mode"],report["profile"],report["reference_loading_rays"])
    if report["objective"]!=("cloud" if cloud else "target"):
        raise ValueError("Report objective disagrees with plan")
    if report["wavelength_nm"] not in config["imaging"][report["mode"]]["wavelengths_nm"]:
        raise ValueError("Wavelength absent from planned band")
    expected={}
    for vi,_ in enumerate(config["views"]):
        prefix=f"wave0_view{vi}"
        if not cloud:
            expected[prefix+"_clean"]=set(seeds)
        for li,_ in enumerate(cases):
            base=f"{prefix}_load{li}"
            if not cloud:
                expected[base+"_target"]=set(seeds)
            for si,illumination in enumerate(illuminations):
                kind=("equilibrium_boundary" if thermal else
                      illumination["name"] if cloud else f"sun{si}")
                expected[f"{base}_{kind}"+("_raw" if cloud else "_background")]=set(seeds)
                if config["imaging"]["profiles"][report["profile"]].get("native_temperature"):
                    expected[f"{base}_{kind}_emission"]=set(seeds)
    if not expected:
        raise ValueError("Empty planned acquisition")
    if len(report["views"])!=len(config["views"])*len(cases)*len(illuminations):
        raise ValueError("Incomplete planned condition inventory")
    return expected


def check_groups(groups,report):
    if {key:set(group) for key,group in groups.items()}!=expected_groups(report):
        raise ValueError("Raw acquisitions do not match all planned conditions and seeds")


def paired_bound_stream(pairs,*,absolute,relative,critical):
    """Online paired mean and variance; live storage is independent of seeds."""
    n=0
    for cpu,gpu in pairs:
        a,b=(np.asarray(frame,dtype=np.float64) for frame in (cpu,gpu))
        if a.shape!=b.shape or a.ndim!=3 or a.shape[-1]!=4 or not a.size:
            raise ValueError("Require matched HxWx4 Stokes frames")
        if not all(np.isfinite(frame).all() for frame in (a,b)):
            raise ValueError("Nonfinite native Stokes")
        n+=1
        delta=b-a
        if n==1:
            mean=delta.copy()
            m2=np.zeros_like(mean)
            mean_a=a[...,0].copy()
            mean_b=b[...,0].copy()
        else:
            if delta.shape!=mean.shape:
                raise ValueError("Replicate film dimensions differ")
            difference=delta-mean
            mean+=difference/n
            m2+=difference*(delta-mean)
            mean_a+=(a[...,0]-mean_a)/n
            mean_b+=(b[...,0]-mean_b)/n
    if n<2:
        raise ValueError("Require at least two paired replicates")
    se=np.sqrt(np.maximum(m2,0)/(n*(n-1)))
    scale=np.maximum(np.abs(mean_a),np.abs(mean_b))
    margin=absolute+relative*scale[...,None]
    ratio=(np.abs(mean)+critical*se)/margin
    if not np.isfinite(ratio).all():
        raise ValueError("Nonfinite equivalence statistic")
    return {"passed":bool(np.all(ratio<=1)),
            "maximum_upper_bound_to_margin":float(ratio.max()),
            "maximum_absolute_mean_delta":float(np.abs(mean).max()),
            "maximum_paired_standard_error":float(se.max()),
            "mean_cpu_I":float(mean_a.mean()),
            "mean_cuda_I":float(mean_b.mean())}


def paired_bound(cpu,gpu,*,absolute,relative,critical):
    return paired_bound_stream(zip(cpu,gpu,strict=True),absolute=absolute,
                               relative=relative,critical=critical)


def open_evidence(path,max_archive_bytes):
    report_raw=read_bounded_file(path/"report.json",max_bytes=16*1024**2)
    report=json.loads(report_raw)
    if report.get("complete") is not True:
        raise ValueError("Require complete native acquisition evidence")
    source=path/"stokes.npz"
    inspect_archive_file(source,max_archive_bytes=max_archive_bytes,
                         max_uncompressed_bytes=max_archive_bytes)
    return report,source,{"report_sha256":sha256(report_raw).hexdigest(),
                          "stokes_sha256":sha256_file(source)}


def comparison_identity(reference, candidate, axis):
    """Vary exactly one backend axis; preserve every other physical control."""
    ra,rb=(acquisition_backend(report) for report in (reference,candidate))
    a,b=ra["optical_storage"],rb["optical_storage"]
    va,vb=(report.get("native_variant") for report in (reference,candidate))
    sparse_modes=("exact_level_zero_sparse","adaptive_hierarchy_sparse")
    for backend in (ra,rb):
        storage=backend["optical_storage"]
        digest=backend["hierarchy_sha256"]
        if storage=="adaptive_hierarchy_sparse":
            if not isinstance(digest,str) or not re.fullmatch(r"[a-f0-9]{64}",digest):
                raise ValueError("Adaptive comparison requires pinned hierarchy evidence")
        elif digest is not None:
            raise ValueError("Unexpected adaptive hierarchy evidence")
        if storage=="dense" and backend["sparse_majorant"] is not None:
            raise ValueError("Dense reference cannot have a sparse majorant")
    if axis=="device":
        if (va,vb)!=(CPU_VARIANT,CUDA_VARIANT):
            raise ValueError("Require explicit CPU reference and CUDA candidate")
        if ra!=rb or a not in ("dense",*sparse_modes):
            raise ValueError("Device comparison requires matched optical storage, hierarchy and tracking")
        return "cpu","cuda"
    if va!=vb or va not in (CPU_VARIANT,CUDA_VARIANT):
        raise ValueError("Backend comparison requires the same native variant")
    if axis=="storage":
        if (a,b)!=("dense","exact_level_zero_sparse") or rb["sparse_majorant"] is not None:
            raise ValueError("Require dense reference and exact level-zero sparse candidate with matched global tracking")
        return "dense","sparse"
    if axis=="reconstruction":
        if (a,b)!=sparse_modes or ra["sparse_majorant"] is not None or rb["sparse_majorant"] is not None:
            raise ValueError("Require exact sparse reference and adaptive sparse candidate with global tracking")
        return "exact","adaptive"
    if axis=="majorant":
        if a!=b or a not in sparse_modes or ra["hierarchy_sha256"]!=rb["hierarchy_sha256"]:
            raise ValueError("Majorant comparison requires matched sparse storage and hierarchy")
        if ra["sparse_majorant"] is not None or rb["sparse_majorant"] is None:
            raise ValueError("Require global reference and local sparse majorant candidate")
        return "global_majorant","local_majorant"
    raise ValueError("Unknown native comparison axis")


def compare(cpu_dir,gpu_dir,*,planned_config,mode,profile,wavelength_nm,
            absolute,relative,confidence,max_archive_bytes,axis="device"):
    if (not all(isfinite(x) for x in (absolute,relative,confidence))
            or absolute<=0 or relative<0 or not 0<confidence<1):
        raise ValueError("Require explicit positive absolute margin and valid confidence")
    cpu,raw_a,hash_a=open_evidence(Path(cpu_dir),max_archive_bytes)
    gpu,raw_b,hash_b=open_evidence(Path(gpu_dir),max_archive_bytes)
    reference_label,candidate_label=comparison_identity(cpu,gpu,axis)
    resolved,_=acquisition_profile(planned_config,mode,profile)
    for report in (cpu,gpu):
        if (report["configuration"]!=resolved or report["mode"]!=mode
                or report["profile"]!=profile or report["wavelength_nm"]!=wavelength_nm):
            raise ValueError("Native report differs from independently supplied acquisition plan")
    if not cpu.get("native_wheel") or cpu["native_wheel"]!=gpu.get("native_wheel"):
        raise ValueError("Native acquisitions must use the same verified native wheel")
    if condition_identity(cpu,axis)!=condition_identity(gpu,axis):
        raise ValueError("Native acquisitions differ in physical or numerical configuration")
    with ZipFile(raw_a) as a, ZipFile(raw_b) as b:
        groups_a,groups_b=(raw_groups(name.removesuffix(".npy") for name in archive.namelist())
                           for archive in (a,b))
        check_groups(groups_a,cpu)
        check_groups(groups_b,gpu)
        if groups_a!=groups_b:
            raise ValueError("Native raw acquisition keys differ")
        shape=(cpu["configuration"]["imaging"]["film_height"],
               cpu["configuration"]["imaging"]["film_width"],4)
        n_tests=len(groups_a)*shape[0]*shape[1]*shape[2]
        if n_tests<1:
            raise ValueError("Invalid native film resolution")
        results={}
        for key,seeds in sorted(groups_a.items()):
            keys=[name for _,name in sorted(seeds.items())]
            # Bonferroni simultaneous two-sided intervals; no assumption of
            # independence across pixels or conditions, only across seed pairs.
            critical=float(t.isf((1-confidence)/(2*n_tests),len(keys)-1))
            if not isfinite(critical):
                raise ValueError("Confidence bound outside numeric range")
            pairs=((load_stokes_frame(a,name,shape=shape,max_frame_bytes=max_archive_bytes),
                    load_stokes_frame(b,name,shape=shape,max_frame_bytes=max_archive_bytes))
                   for name in keys)
            results[key]={"seed_count":len(keys),"critical_t":critical,
                          **paired_bound_stream(pairs,absolute=absolute,relative=relative,critical=critical)}
    if axis!="device":
        for row in results.values():
            row[f"mean_{reference_label}_I"]=row.pop("mean_cpu_I")
            row[f"mean_{candidate_label}_I"]=row.pop("mean_cuda_I")
    receipt={"scope":"paired-seed simultaneous raw Stokes equivalence screen",
            "comparison_axis":axis,
            "passed":all(row["passed"] for row in results.values()),
            reference_label:hash_a,candidate_label:hash_b,"profile":cpu["profile"],"mode":cpu["mode"],
            "wavelength_nm":wavelength_nm,"native_wheel":cpu["native_wheel"],
            "plan_sha256":sha256(json.dumps(planned_config,sort_keys=True).encode()).hexdigest(),
            "radiance_units":cpu["radiance_units"],"absolute_margin":absolute,
            "relative_margin":relative,"confidence":confidence,"comparisons":n_tests,
            "acquisitions":results}
    receipt["backends"]={reference_label:acquisition_backend(cpu),candidate_label:acquisition_backend(gpu)}
    if axis!="device":
        receipt["native_variant"]=cpu["native_variant"]
        receipt["recorded_model_preparation"]={
            reference_label:cpu.get("model_preparation"),
            candidate_label:gpu.get("model_preparation")}
        receipt["recorded_cloud_timings"]={
            label:[view.get("timing") for view in report["views"]]
            for label,report in ((reference_label,cpu),(candidate_label,gpu))}
        receipt["performance_scope"]="Recorded per-run observations; not peak memory or repeated timing qualification"
    return receipt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    reference=p.add_mutually_exclusive_group(required=True)
    reference.add_argument("--cpu",type=Path)
    reference.add_argument("--dense",type=Path)
    reference.add_argument("--exact",type=Path)
    reference.add_argument("--global-majorant",type=Path)
    candidate=p.add_mutually_exclusive_group(required=True)
    candidate.add_argument("--cuda",type=Path)
    candidate.add_argument("--sparse",type=Path)
    candidate.add_argument("--adaptive",type=Path)
    candidate.add_argument("--local-majorant",type=Path)
    for key in ("config","output"):
        p.add_argument("--"+key,type=Path,required=True)
    for key in ("absolute","relative","confidence"):
        p.add_argument("--"+key,type=float,required=True)
    p.add_argument("--max-archive-bytes",type=int,required=True)
    p.add_argument("--mode",choices=("visible","thermal"),required=True)
    p.add_argument("--profile",required=True)
    p.add_argument("--wavelength-nm",type=int,required=True)
    args=p.parse_args()
    pairs=(("device",args.cpu,args.cuda),("storage",args.dense,args.sparse),
           ("reconstruction",args.exact,args.adaptive),("majorant",args.global_majorant,args.local_majorant))
    selected=[(axis,reference,candidate) for axis,reference,candidate in pairs
              if reference is not None and candidate is not None]
    if len(selected)!=1:
        p.error("Use a matched CPU/CUDA, dense/sparse, exact/adaptive or global/local majorant pair")
    axis,reference,candidate=selected[0]
    plan=json.loads(read_bounded_file(args.config,max_bytes=16*1024**2))
    result=compare(reference,candidate,planned_config=plan,mode=args.mode,profile=args.profile,
                   wavelength_nm=args.wavelength_nm,absolute=args.absolute,relative=args.relative,
                   confidence=args.confidence,max_archive_bytes=args.max_archive_bytes,axis=axis)
    with args.output.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
    if not result["passed"]:
        raise ArithmeticError("Native backend equivalence not established")


if __name__=="__main__":
    main()
