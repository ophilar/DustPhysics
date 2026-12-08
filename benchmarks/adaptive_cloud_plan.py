"""Create an independent confirmation configuration from completed cloud pilots."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
from random import Random
from benchmarks.vehicle_imaging import acquisition_profile,cloud_condition_inventory,confirmation_batch_limit,confirmation_resource_usage
from benchmarks.compare_native_renderers import expected_groups
from dustphysics.cloud_acquisition import independent_confirmation_batches,integrated_batch_metrics
from scripts.source_acquisition import read_bounded_file,sha256_file


def plan(config,reports,*,mode,profile,rejection_halfwidth_pp,
         radiance_relative_halfwidth_percent,min_batches,max_batches,seed,
         max_primary_samples,max_raw_array_bytes):
    if type(seed) is not int or not 0<=seed<2**32:
        raise ValueError("Require explicit unsigned 32-bit confirmation seed")
    if any(type(n) is not int for n in (min_batches,max_batches)) or not 2<=min_batches<=max_batches:
        raise ValueError("Require explicit valid confirmation batch bounds")
    resolved,controls=acquisition_profile(config,mode,profile)
    if controls.get("objective")!="cloud":
        raise ValueError("Adaptive confirmation is for cloud acquisition only")
    groups=[]
    waves=set()
    inventories={}
    pilot_seeds=set(resolved["imaging"][mode]["seeds"])
    first=None
    for report in reports:
        if (report["complete"] is not True or report["objective"]!="cloud"
                or report["mode"]!=mode or report["profile"]!=profile
                or report["configuration"]!=resolved):
            raise ValueError("Pilot differs from independently supplied plan")
        expected_groups(report)
        if first is None:
            first=report
        elif any(report[k]!=first[k] for k in ("snapshot","grid","native_variant","native_wheel","packages","loading_model",
                                             "reference_loading_rays","radiance_units","radiation_component")):
            raise ValueError("Unmatched pilot provenance")
        wavelength=report["wavelength_nm"]
        if wavelength in waves:
            raise ValueError("Duplicate pilot wavelength")
        waves.add(wavelength)
        inventories[wavelength]=cloud_condition_inventory(report)
        groups.extend(case["replicates"] for _,case in inventories[wavelength].values())
    if first is None:
        raise ValueError("Require pilot condition evidence")
    spectral=len(waves)>1
    if spectral:
        response=resolved["imaging"]["cloud"]["spectral_responses"][mode]
        nodes=response["wavelengths_nm"]
        if set(nodes)!=waves:
            raise ValueError("Spectral confirmation requires all planned response nodes")
        for key in inventories[nodes[0]]:
            groups.extend(integrated_batch_metrics([w*1e-9 for w in nodes],
                          [inventories[w][key][1]["replicates"] for w in nodes],
                          response["response"]))
    resource_limit=confirmation_batch_limit(resolved,mode,profile,first["reference_loading_rays"],len(waves),
                                            max_primary_samples=max_primary_samples,max_raw_array_bytes=max_raw_array_bytes)
    effective_max=min(max_batches,resource_limit)
    if effective_max<min_batches:
        raise ValueError("Aggregate budget cannot accommodate minimum confirmation batches")
    decision=independent_confirmation_batches(groups,
        rejection_halfwidth_pp=rejection_halfwidth_pp,
        radiance_relative_halfwidth_percent=radiance_relative_halfwidth_percent,
        min_batches=min_batches,max_batches=effective_max)
    decision.update(resource_usage=confirmation_resource_usage(resolved,mode,profile,first["reference_loading_rays"],
                                                                len(waves),decision["confirmation_batches"]),
                    requested_max_batches=max_batches,effective_max_batches=effective_max,
                    spectral_precision_planned=spectral)
    if decision["confirmation_batches"]>2**32-len(pilot_seeds):
        raise ValueError("Confirmation seed space exhausted")
    rng=Random(seed)
    seeds=[]
    used=set(pilot_seeds)
    while len(seeds)<decision["confirmation_batches"]:
        candidate=rng.randrange(2**32)
        if candidate not in used:
            used.add(candidate)
            seeds.append(candidate)
    # Copy the unresolved profile, not the already refined camera/grid.
    result=deepcopy(config)
    profiles=result["imaging"]["profiles"]
    name=profile+"_confirmation"
    if name in profiles:
        raise ValueError("Confirmation profile already exists")
    profiles[name]={**deepcopy(profiles[profile]),"seeds":seeds,
                    "confirmation":{"snapshot":first["snapshot"],"mode":mode,
                                    "wavelengths_nm":sorted(waves),
                                    "native_variant":first["native_variant"],"native_wheel":first["native_wheel"],
                                    "rejection_halfwidth_pp":rejection_halfwidth_pp,
                                    "radiance_relative_halfwidth_percent":radiance_relative_halfwidth_percent,
                                    "spectral_precision_planned":spectral,
                                    "max_primary_samples":max_primary_samples,
                                    "max_raw_array_bytes":max_raw_array_bytes}}
    decision.update(profile=name,mode=mode,pilot_wavelengths_nm=sorted(waves),
                    pilot_seeds=sorted(pilot_seeds),confirmation_seeds=seeds,
                    pilot_snapshot=first["snapshot"])
    return result,decision


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("config","output","decision"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--pilot",type=Path,nargs="+",required=True)
    p.add_argument("--mode",choices=("visible","thermal"),required=True)
    p.add_argument("--profile",required=True)
    p.add_argument("--rejection-halfwidth-pp",type=float,required=True)
    p.add_argument("--radiance-relative-halfwidth-percent",type=float,required=True)
    p.add_argument("--min-batches",type=int,required=True)
    p.add_argument("--max-batches",type=int,required=True)
    p.add_argument("--seed",type=int,required=True)
    p.add_argument("--max-primary-samples",type=int,required=True)
    p.add_argument("--max-raw-array-bytes",type=int,required=True)
    a=p.parse_args()
    def read(path):
        return json.loads(read_bounded_file(path,max_bytes=16*1024**2))
    result,decision=plan(read(a.config),[read(path) for path in a.pilot],
        mode=a.mode,profile=a.profile,rejection_halfwidth_pp=a.rejection_halfwidth_pp,
        radiance_relative_halfwidth_percent=a.radiance_relative_halfwidth_percent,
        min_batches=a.min_batches,max_batches=a.max_batches,seed=a.seed,
        max_primary_samples=a.max_primary_samples,max_raw_array_bytes=a.max_raw_array_bytes)
    decision["pilot_report_sha256"]=[sha256_file(path) for path in a.pilot]
    with a.output.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
    with a.decision.open("x") as stream:
        json.dump(decision,stream,indent=2,allow_nan=False)
    print(json.dumps(decision,allow_nan=False))


if __name__=="__main__":
    main()
