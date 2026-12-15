"""Assemble cloud-only wavelength artifacts into matched spectral channels."""
import argparse
from math import isclose
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scripts.source_acquisition import read_bounded_file, inspect_archive_file
from dustphysics.stokes_archive import StokesArchive, load_stokes_frame
from benchmarks.compare_native_renderers import raw_groups, check_groups
from benchmarks.vehicle_imaging import cloud_condition_inventory,acquisition_backend

REPORT_BYTES=16*1024**2
ARCHIVE_BYTES=256*1024**2
from dustphysics.cloud_acquisition import cloud_maps, integrate_stokes, rejection_precision,confirmation_precision_met


def read_shards(root, *, max_archive_bytes=ARCHIVE_BYTES):
    """Retain only report metadata; load image arrays one condition at a time."""
    shards={}
    for path in sorted(root.rglob("vehicle-imaging-evidence/report.json")):
        report=json.loads(read_bounded_file(path,max_bytes=REPORT_BYTES))
        if report["objective"]!="cloud" or report["complete"] is not True:
            raise ValueError(f"Require complete cloud-only report: {path}")
        waves={case["wavelength_m"] for case in report["views"]}
        wavelength,=waves
        node=round(wavelength*1e9,9)
        if node!=report["wavelength_nm"] or node in shards:
            raise ValueError(f"Invalid or duplicate wavelength {node}")
        source=path.parent/"stokes.npz"
        inventory=inspect_archive_file(source,max_archive_bytes=max_archive_bytes,
                                       max_uncompressed_bytes=max_archive_bytes)
        check_groups(raw_groups([row["name"].removesuffix(".npy") for row in inventory]),report)
        cases={}
        for key,(view,case) in cloud_condition_inventory(report).items():
            cases[key]={"loading_factor":view["loading"]["factor"],
                        "view":view["view"],"illumination":view["illumination"],
                        "scenario":{k:case[k] for k in ("name","dust_k","environment_k") if k in case},
                        "tau":view["central_sightline_tau"],
                        "seeds":tuple(item["seed"] for item in case["replicates"]),
                        "prefix":case["array_prefix"],"archive":source}
        shards[node]=(report,cases)
    return shards


def run(root,output,mode,profile, *, solar_reference=None,max_archive_bytes=ARCHIVE_BYTES):
    import mitsuba as mi
    mi.set_variant("scalar_mono_polarized")
    shards=read_shards(root,max_archive_bytes=max_archive_bytes)
    if not shards:
        raise ValueError("No cloud wavelength artifacts")
    first,cases=next(iter(shards.values()))
    response=first["configuration"]["imaging"]["cloud"]["spectral_responses"][mode]
    nodes=response["wavelengths_nm"]
    if set(shards)!=set(nodes):
        raise ValueError(f"Expected spectral nodes {nodes}; obtained {sorted(shards)}")
    provenance_fields=("snapshot","configuration","grid","radiance_units",
                       "radiation_component","native_variant","native_wheel","packages",
                       "objective","loading_model")
    for report,other in shards.values():
        if (report["mode"]!=mode or report["profile"]!=profile
            or any(report[key]!=first[key] for key in provenance_fields)
            or acquisition_backend(report)!=acquisition_backend(first)
            or set(other)!=set(cases)):
            raise ValueError("Unmatched spectral experiment provenance or conditions")
    waves=np.asarray(nodes,dtype=float)*1e-9
    scattered=mode=="visible" or first.get("radiation_component")=="external_scattering"
    weights=np.asarray(response["response"],dtype=float)
    physical_spectrum=first["radiance_units"]=="W m^-3 sr^-1"
    ground_solar=first["configuration"]["imaging"].get("ground_solar")
    if ground_solar is not None and (mode!="visible" or not physical_spectrum or solar_reference is not None):
        raise ValueError("Ground-solar images already contain physical spectral illumination")
    illumination_spectrum={"kind":"ASTM G173-03 ground-level source already in transport images" if ground_solar is not None else "thermal SI spectrum already in transport images" if physical_spectrum else "flat normalized incident spectrum"}
    if solar_reference is not None and scattered and not physical_spectrum:
        from scripts.fetch_solar_spectrum import node_irradiance
        irradiance,provenance=node_irradiance(solar_reference,nodes)
        # Normalize by the peak for relative rejection; do not label output
        # as absolute ground-level radiance. All channels use one reference.
        relative=irradiance/irradiance.max()
        weights=weights*relative[:,None]
        illumination_spectrum={"kind":"TSIS-1 top-of-atmosphere relative spectral weighting",
            "source":provenance,"native_node_irradiance":irradiance.tolist(),
            "relative_node_weights":relative.tolist(),
            "reference":"maximum sampled node irradiance in this band"}
    def integrate(images):
        return integrate_stokes(waves,images,weights)
    report={"mode":mode,"profile":profile,"objective":"cloud",
            "radiation_component":"external_scattering" if scattered else "total_thermal_observed",
            "analyzer_metric_scope":"external scattering rejection" if scattered else "total observed attenuation, not external scattering rejection",
            "response":response,"illumination_spectrum":illumination_spectrum,
            "effective_response_weights":weights.tolist(),
            "snapshot":first["snapshot"],"grid":first["grid"],
            "configuration":first["configuration"],
            "radiance_units":("W m^-2 sr^-1" if physical_spectrum else "relative spectral integral in metres"),
            "input_provenance":{key:first[key] for key in provenance_fields},
            "conditions":[]}
    report.update(acquisition_backend(first))
    if "reconstruction" in first:
        report["reconstruction"]=first["reconstruction"]
    output.mkdir()
    arrays=StokesArchive(output)
    shape=(first["configuration"]["imaging"]["film_height"],
           first["configuration"]["imaging"]["film_width"],4)
    for index,(key,reference) in enumerate(cases.items()):
        aligned=[shards[node][1][key] for node in nodes]
        for other in aligned:
            if (any(other[name]!=reference[name] for name in ("view","illumination","scenario","seeds"))
                or not isclose(other["loading_factor"],reference["loading_factor"],
                               rel_tol=8*np.finfo(float).eps,abs_tol=0.)):
                raise ValueError(f"Spectral condition mismatch: {key}; loading {other['loading_factor']} vs {reference['loading_factor']}")
        from contextlib import ExitStack
        with ExitStack() as stack:
            sources=[stack.enter_context(ZipFile(case["archive"])) for case in aligned]
            def load_integrated(suffix):
                return integrate(load_stokes_frame(source,case["prefix"]+suffix,
                                                   max_frame_bytes=max_archive_bytes,shape=shape)
                                 for source,case in zip(sources,aligned,strict=True))
            images={name:load_integrated("_"+name) for name in ("observed","clean","dust_source")}
            channel_replicates=[[] for _ in response["channels"]]
            for seed in reference["seeds"]:
                replicate=load_integrated(f"_seed{seed}_observed")
                for ci,channel in enumerate(response["channels"]):
                    prefix=f"condition{index}_{channel}"
                    arrays[f"{prefix}_seed{seed}_observed"]=replicate[ci]
                    _,m=cloud_maps(replicate[ci],images["clean"][ci],
                                   first["configuration"]["imaging"]["analyzer_angles_deg"])
                    channel_replicates[ci].append({"seed":seed,**m})
                del replicate
        result={"view":reference["view"],"illumination":reference["illumination"],
                "scenario":reference["scenario"],"reference_tau":key[1],
                "loading_factor":reference["loading_factor"],"spectral_loading_factors":[case["loading_factor"] for case in aligned],"spectral_tau":[case["tau"] for case in aligned],
                "channels":[]}
        for ci,channel in enumerate(response["channels"]):
            prefix=f"condition{index}_{channel}"
            obs,bg,source=(images[name][ci] for name in ("observed","clean","dust_source"))
            maps,metrics=cloud_maps(obs,bg,first["configuration"]["imaging"]["analyzer_angles_deg"])
            arrays.update({f"{prefix}_{name}":image[ci] for name,image in images.items()})
            arrays.update({f"{prefix}_{name}":image for name,image in maps.items()})
            per_seed=channel_replicates[ci]
            controls=first["configuration"]["imaging"]["profiles"][profile]
            confirmation=controls.get("confirmation")
            precision=rejection_precision(per_seed,target_halfwidth_pp=confirmation["rejection_halfwidth_pp"] if confirmation else .1)
            result["channels"].append({"channel":channel,"array_prefix":prefix,**metrics,
                "dust_source_nonphysical_pixels":int(np.count_nonzero(
                    (source[...,0]<0)|(np.linalg.norm(source[...,1:],axis=-1)>source[...,0]))),
                "replicates":per_seed,
                "pilot_precision":precision})
            if confirmation and confirmation["spectral_precision_planned"] and solar_reference is None:
                result["channels"][-1]["confirmation_precision_met"]=confirmation_precision_met(precision,confirmation)
        report["conditions"].append(result)
        print(json.dumps({"mode":mode,"profile":profile,"radiation_component":report["radiation_component"],"illumination_spectrum":illumination_spectrum["kind"],
              "view":reference["view"]["name"],"reference_tau":key[1],"illumination":key[2],"scenario":key[3],
              "channels":[{"channel":ch["channel"],"unfiltered_radiance_sum":ch["unfiltered_radiance_sum"],
                "analyzers":ch["analyzers"],"pilot_precision":ch["pilot_precision"]} for ch in result["channels"]]},allow_nan=False),flush=True)
    arrays.finish()
    (output/"stokes.npz").rename(output/"band_stokes.npz")
    (output/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"mode":mode,"profile":profile,"conditions":len(report["conditions"]),
                      "channels":response["channels"],"scope":response["scope"]}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--mode",choices=("visible","thermal"),required=True)
    p.add_argument("--profile",required=True)
    p.add_argument("--max-archive-bytes",type=int,default=ARCHIVE_BYTES)
    p.add_argument("--solar-reference",type=Path,help="Verified TSIS-1 acquisition directory; external scattering only")
    args=p.parse_args()
    run(args.root,args.output,args.mode,args.profile,solar_reference=args.solar_reference,
        max_archive_bytes=args.max_archive_bytes)
