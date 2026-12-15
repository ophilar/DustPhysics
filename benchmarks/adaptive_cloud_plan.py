"""Create an independent confirmation configuration from completed cloud pilots."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
from random import Random
from benchmarks.vehicle_imaging import acquisition_profile,cloud_condition_inventory,confirmation_batch_limit,confirmation_resource_usage,acquisition_backend
from benchmarks.compare_native_renderers import expected_groups
from dustphysics.cloud_acquisition import independent_confirmation_batches,integrated_batch_metrics,rejection_precision,confirmation_precision_met
from scripts.source_acquisition import read_bounded_file,sha256_file


def acquisition_groups(resolved,reports,*,mode,profile):
    """Match complete monochromatic and integrated linear sufficient statistics."""
    groups=[]
    waves=set()
    inventories={}
    first=None
    for report in reports:
        if (report["complete"] is not True or report["objective"]!="cloud"
                or report["mode"]!=mode or report["profile"]!=profile
                or report["configuration"]!=resolved):
            raise ValueError("Acquisition differs from independently supplied plan")
        expected_groups(report)
        if first is None:
            first=report
        elif (any(report[k]!=first[k] for k in ("snapshot","grid","native_variant","native_wheel","packages","loading_model",
                                             "reference_loading_rays","radiance_units","radiation_component"))
              or acquisition_backend(report)!=acquisition_backend(first)):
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
    return groups,waves,first,spectral


def plan(config,reports,*,mode,profile,rejection_halfwidth_pp,
         radiance_relative_halfwidth_percent,min_batches,max_batches,seed,
         max_primary_samples,max_raw_array_bytes):
    if type(seed) is not int or not 0<=seed<2**32:
        raise ValueError("Require explicit unsigned 32-bit confirmation seed")
    if any(type(n) is not int for n in (min_batches,max_batches)) or not 2<=min_batches<=max_batches:
        raise ValueError("Require explicit valid confirmation batch bounds")
    resolved,controls=acquisition_profile(config,mode,profile)
    if controls.get("objective")!="cloud" or "confirmation" in controls:
        raise ValueError("Adaptive confirmation requires an independent cloud pilot profile")
    groups,waves,first,spectral=acquisition_groups(resolved,reports,mode=mode,profile=profile)
    pilot_seeds=set(resolved["imaging"][mode]["seeds"])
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
                                    "backend":acquisition_backend(first),
                                    "rejection_halfwidth_pp":rejection_halfwidth_pp,
                                    "radiance_relative_halfwidth_percent":radiance_relative_halfwidth_percent,
                                    "spectral_precision_planned":spectral,
                                    "max_primary_samples":max_primary_samples,
                                    "max_raw_array_bytes":max_raw_array_bytes}}
    decision.update(profile=name,mode=mode,pilot_wavelengths_nm=sorted(waves),
                    pilot_seeds=sorted(pilot_seeds),confirmation_seeds=seeds,
                    pilot_snapshot=first["snapshot"])
    return result,decision


def run_progressive(config, *, mode, profile, wavelengths, reference_rays,
                    output, render, options):
    """Execute a bounded pilot, then a fixed independent confirmation.

    The existing planner determines a fresh sample count. Never repeatedly
    peek at nominal pointwise intervals or pool the pilot into confirmation.
    render(resolved, profile, wavelength, output_path) owns native acquisition.
    Total budgets include both stages and conservative integrated-band payload.
    """
    from math import isfinite
    resolved,controls=acquisition_profile(config,mode,profile)
    if controls.get("objective")!="cloud" or "confirmation" in controls:
        raise ValueError("Progressive acquisition requires a cloud pilot profile")
    if set(options)!={"rejection_halfwidth_pp","radiance_relative_halfwidth_percent",
                     "min_batches","max_batches","seed","max_primary_samples","max_raw_array_bytes"}:
        raise ValueError("Require explicit progressive precision and resource controls")
    if (any(type(options[k]) is not int or options[k]<1 for k in
            ("min_batches","max_batches","max_primary_samples","max_raw_array_bytes"))
            or not 2<=options["min_batches"]<=options["max_batches"]
            or type(options["seed"]) is not int or not 0<=options["seed"]<2**32
            or any(not isfinite(options[k]) or options[k]<=0 for k in
                   ("rejection_halfwidth_pp","radiance_relative_halfwidth_percent"))):
        raise ValueError("Invalid progressive precision or resource controls")
    wavelengths=list(wavelengths)
    band=resolved["imaging"][mode]
    if (not wavelengths or len(set(wavelengths))!=len(wavelengths)
            or any(w not in band["wavelengths_nm"] for w in wavelengths)
            or ("wavelength_nm" in controls and wavelengths!=[controls["wavelength_nm"]])):
        raise ValueError("Progressive wavelengths differ from pilot plan")
    if len(wavelengths)>1 and set(wavelengths)!=set(
            resolved["imaging"]["cloud"]["spectral_responses"][mode]["wavelengths_nm"]):
        raise ValueError("Progressive spectral acquisition requires every response node")
    pilot_usage=confirmation_resource_usage(resolved,mode,profile,reference_rays,
                                          len(wavelengths),len(band["seeds"]))
    minimum=confirmation_resource_usage(resolved,mode,profile,reference_rays,
                                          len(wavelengths),options["min_batches"])
    limits={"primary_samples":options["max_primary_samples"],
            "raw_array_bytes":options["max_raw_array_bytes"]}
    remaining={k:limits[k]-pilot_usage[k] for k in limits}
    if any(remaining[k]<minimum[k] for k in remaining):
        raise ValueError("Total progressive budget cannot accommodate pilot and minimum confirmation")
    output=Path(output)
    output.mkdir()
    def acquire(stage, resolved, name):
        records, paths=[],[]
        for w in wavelengths:
            directory=output/stage/str(w)/"vehicle-imaging-evidence"
            directory.parent.mkdir(parents=True)
            render(resolved,name,w,directory)
            path=directory/"report.json"
            records.append(json.loads(read_bounded_file(path,max_bytes=16*1024**2)))
            paths.append(path)
        return records,paths
    pilots,pilot_paths=acquire("pilot",resolved,profile)
    if any(report["reference_loading_rays"]!=reference_rays for report in pilots):
        raise ValueError("Pilot loading reference differs from preflight resource plan")
    confirmation_config,decision=plan(config,pilots,mode=mode,profile=profile,
        **(options|{"max_primary_samples":remaining["primary_samples"],
                    "max_raw_array_bytes":remaining["raw_array_bytes"]}))
    decision.update(pilot_usage=pilot_usage,total_budget=limits,
                    pilot_report_sha256=[sha256_file(path) for path in pilot_paths])
    for name,value in (("confirmation-config.json",confirmation_config),("decision.json",decision)):
        with (output/name).open("x") as stream:
            json.dump(value,stream,indent=2,allow_nan=False)
    name=decision["profile"]
    final_config,final_controls=acquisition_profile(confirmation_config,mode,name)
    confirmed,confirmation_paths=acquire("confirmation",final_config,name)
    groups,waves,first,spectral=acquisition_groups(final_config,confirmed,mode=mode,profile=name)
    from benchmarks.vehicle_imaging import validate_confirmation_identity
    for report in confirmed:
        validate_confirmation_identity(final_controls,snapshot=report["snapshot"],mode=mode,
            wavelength_nm=report["wavelength_nm"],variant=report["native_variant"],
            wheel=report["native_wheel"],backend=acquisition_backend(report))
    if waves!=set(wavelengths) or set(decision["pilot_seeds"])&set(decision["confirmation_seeds"]):
        raise ValueError("Confirmation seed or wavelength inventory mismatch")
    precision=[rejection_precision(rows,target_halfwidth_pp=options["rejection_halfwidth_pp"])
               for rows in groups]
    passed=all(confirmation_precision_met(item,options) for item in precision)
    receipt={"complete":True,"precision_met":passed,
             "stop_reason":"precision_met" if passed else "fixed_confirmation_precision_unresolved",
             "method":"independent fixed-size confirmation selected from pilot variance; nominal pointwise intervals",
             "spectral_precision":spectral,"confirmation_seeds":decision["confirmation_seeds"],
             "pilot_report_sha256":decision["pilot_report_sha256"],
             "confirmation_report_sha256":[sha256_file(path) for path in confirmation_paths],
             "resource_usage":{k:pilot_usage[k]+decision["resource_usage"][k] for k in limits},
             "precision":precision}
    with (output/"progressive-result.json").open("x") as stream:
        json.dump(receipt,stream,indent=2,allow_nan=False)
    return receipt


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
