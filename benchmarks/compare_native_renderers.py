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

import numpy as np
from scipy.stats import t

from dustphysics.imaging import CPU_VARIANT, CUDA_VARIANT
from benchmarks.vehicle_imaging import acquisition_conditions, acquisition_profile
from scripts.source_acquisition import read_bounded_file, inspect_archive_file, sha256_file

RAW = re.compile(r"(.+)_seed([0-9]+)_(raw|target|background|clean)$")
MATCH_FIELDS = ("loading_model","loading_cases","scope","mode","profile",
                "radiation_component","reference_loading_rays","radiance_units",
                "snapshot","grid","configuration","packages","objective","wavelength_nm")


def condition_identity(report):
    """Match geometry, source, loading and exact acquisition profile."""
    return {key:report[key] for key in MATCH_FIELDS}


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
    if not expected:
        raise ValueError("Empty planned acquisition")
    if len(report["views"])!=len(config["views"])*len(cases)*len(illuminations):
        raise ValueError("Incomplete planned condition inventory")
    return expected


def check_groups(groups,report):
    if {key:set(group) for key,group in groups.items()}!=expected_groups(report):
        raise ValueError("Raw acquisitions do not match all planned conditions and seeds")


def stokes_pair(cpu,gpu):
    a,b=np.asarray(cpu,dtype=np.float64),np.asarray(gpu,dtype=np.float64)
    if a.shape!=b.shape or a.ndim!=4 or a.shape[-1]!=4 or a.shape[0]<2:
        raise ValueError("Require matched replicate, height, width, Stokes arrays")
    if not all(np.isfinite(x).all() for x in (a,b)):
        raise ValueError("Nonfinite native Stokes")
    return a,b


def paired_bound(cpu,gpu,*,absolute,relative,critical):
    a,b=stokes_pair(cpu,gpu)
    d=b-a
    mean=d.mean(axis=0)
    se=d.std(axis=0,ddof=1)/sqrt(a.shape[0])
    # One intensity-derived scale per pixel across all Stokes components.
    scale=np.maximum(np.abs(a[...,0].mean(axis=0)),np.abs(b[...,0].mean(axis=0)))
    margin=absolute+relative*scale[...,None]
    upper=np.abs(mean)+critical*se
    ratio=upper/margin
    return {"passed":bool(np.all(ratio<=1)),
            "maximum_upper_bound_to_margin":float(ratio.max()),
            "maximum_absolute_mean_delta":float(np.abs(mean).max()),
            "maximum_paired_standard_error":float(se.max()),
            "mean_cpu_I":float(a[...,0].mean()),
            "mean_cuda_I":float(b[...,0].mean())}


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


def compare(cpu_dir,gpu_dir,*,planned_config,mode,profile,wavelength_nm,
            absolute,relative,confidence,max_archive_bytes):
    if (not all(isfinite(x) for x in (absolute,relative,confidence))
            or absolute<=0 or relative<0 or not 0<confidence<1):
        raise ValueError("Require explicit positive absolute margin and valid confidence")
    cpu,raw_a,hash_a=open_evidence(Path(cpu_dir),max_archive_bytes)
    gpu,raw_b,hash_b=open_evidence(Path(gpu_dir),max_archive_bytes)
    if cpu.get("native_variant")!=CPU_VARIANT or gpu.get("native_variant")!=CUDA_VARIANT:
        raise ValueError("Require explicit CPU reference and CUDA candidate")
    resolved,_=acquisition_profile(planned_config,mode,profile)
    for report in (cpu,gpu):
        if (report["configuration"]!=resolved or report["mode"]!=mode
                or report["profile"]!=profile or report["wavelength_nm"]!=wavelength_nm):
            raise ValueError("Native report differs from independently supplied acquisition plan")
    if not cpu.get("native_wheel") or cpu["native_wheel"]!=gpu.get("native_wheel"):
        raise ValueError("CPU and CUDA must use the same verified native wheel")
    if condition_identity(cpu)!=condition_identity(gpu):
        raise ValueError("Native acquisitions differ in physical or numerical configuration")
    with np.load(raw_a,allow_pickle=False) as a, np.load(raw_b,allow_pickle=False) as b:
        groups_a,groups_b=raw_groups(a.files),raw_groups(b.files)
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
            ar,br=[np.stack([archive[name] for name in keys]) for archive in (a,b)]
            if ar.shape[1:]!=shape or br.shape[1:]!=shape:
                raise ValueError("Raw image shape differs from declared film")
            results[key]={"seed_count":len(keys),"critical_t":critical,
                          **paired_bound(ar,br,absolute=absolute,relative=relative,critical=critical)}
    return {"scope":"paired-seed simultaneous raw Stokes equivalence screen",
            "passed":all(row["passed"] for row in results.values()),
            "cpu":hash_a,"cuda":hash_b,"profile":cpu["profile"],"mode":cpu["mode"],
            "wavelength_nm":wavelength_nm,"native_wheel":cpu["native_wheel"],
            "plan_sha256":sha256(json.dumps(planned_config,sort_keys=True).encode()).hexdigest(),
            "radiance_units":cpu["radiance_units"],"absolute_margin":absolute,
            "relative_margin":relative,"confidence":confidence,"comparisons":n_tests,
            "acquisitions":results}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("cpu","cuda","config","output"):
        p.add_argument("--"+key,type=Path,required=True)
    for key in ("absolute","relative","confidence"):
        p.add_argument("--"+key,type=float,required=True)
    p.add_argument("--max-archive-bytes",type=int,required=True)
    p.add_argument("--mode",choices=("visible","thermal"),required=True)
    p.add_argument("--profile",required=True)
    p.add_argument("--wavelength-nm",type=int,required=True)
    args=p.parse_args()
    plan=json.loads(read_bounded_file(args.config,max_bytes=16*1024**2))
    result=compare(args.cpu,args.cuda,planned_config=plan,mode=args.mode,profile=args.profile,
                   wavelength_nm=args.wavelength_nm,absolute=args.absolute,relative=args.relative,
                   confidence=args.confidence,max_archive_bytes=args.max_archive_bytes)
    with args.output.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
    if not result["passed"]:
        raise ArithmeticError("Native CPU/CUDA equivalence not established")


if __name__=="__main__":
    main()
