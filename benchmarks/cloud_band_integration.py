"""Assemble cloud-only wavelength artifacts into matched spectral channels."""
import argparse
from math import isclose
import json
from pathlib import Path
import numpy as np
from dustphysics.cloud_acquisition import cloud_maps, integrate_stokes, rejection_precision


def read_shards(root):
    shards={}
    for path in sorted(root.rglob("vehicle-imaging-evidence/report.json")):
        report=json.loads(path.read_text())
        if report["objective"]!="cloud" or not report["complete"]:
            raise ValueError(f"Require complete cloud-only report: {path}")
        waves={case["wavelength_m"] for case in report["views"]}
        wavelength,=waves
        node=round(wavelength*1e9,9)
        if node in shards:
            raise ValueError(f"Duplicate wavelength {node}")
        cases={}
        with np.load(path.parent/"stokes.npz",allow_pickle=False) as arrays:
            for view in report["views"]:
                for case in view["cloud_cases"]:
                    key=(view["view"]["name"],view["loading"]["requested_reference_tau"],
                         None if view["illumination"] is None else view["illumination"]["name"],
                         case["name"])
                    prefix=case["array_prefix"]
                    if key in cases:
                        raise ValueError(f"Duplicate cloud condition {key}")
                    seeds=tuple(item["seed"] for item in case["replicates"])
                    cases[key]={"loading_factor":view["loading"]["factor"],
                                "view":view["view"],"illumination":view["illumination"],
                                "scenario":{k:case[k] for k in ("name","dust_k","environment_k") if k in case},
                                "tau":view["central_sightline_tau"],"seeds":seeds,
                                **{name:arrays[f"{prefix}_{name}"] for name in ("observed","clean","dust_source")},
                                "replicates":[arrays[f"{prefix}_seed{seed}_observed"] for seed in seeds]}
        shards[node]=(report,cases)
    return shards


def run(root,output,mode,profile, *, solar_reference=None):
    import mitsuba as mi
    mi.set_variant("scalar_mono_polarized")
    shards=read_shards(root)
    if not shards:
        raise ValueError("No cloud wavelength artifacts")
    first,cases=next(iter(shards.values()))
    response=first["configuration"]["imaging"]["cloud"]["spectral_responses"][mode]
    nodes=response["wavelengths_nm"]
    if set(shards)!=set(nodes):
        raise ValueError(f"Expected spectral nodes {nodes}; obtained {sorted(shards)}")
    for report,other in shards.values():
        if (report["mode"]!=mode or report["profile"]!=profile
            or report["snapshot"]!=first["snapshot"]
            or report["configuration"]!=first["configuration"]
            or report["grid"]!=first["grid"] or set(other)!=set(cases)):
            raise ValueError("Unmatched spectral experiment provenance or conditions")
    waves=np.asarray(nodes,dtype=float)*1e-9
    scattered=mode=="visible" or first.get("radiation_component")=="external_scattering"
    weights=np.asarray(response["response"],dtype=float)
    physical_thermal=first["radiance_units"]=="W m^-3 sr^-1"
    illumination_spectrum={"kind":"thermal SI spectrum already in transport images" if physical_thermal else "flat normalized incident spectrum"}
    if solar_reference is not None and scattered and not physical_thermal:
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
            "response":response,"illumination_spectrum":illumination_spectrum,
            "effective_response_weights":weights.tolist(),
            "snapshot":first["snapshot"],"grid":first["grid"],
            "configuration":first["configuration"],"conditions":[]}
    output.mkdir()
    arrays={}
    for index,(key,reference) in enumerate(cases.items()):
        aligned=[shards[node][1][key] for node in nodes]
        for other in aligned:
            if (any(other[name]!=reference[name] for name in ("view","illumination","scenario","seeds"))
                or not isclose(other["loading_factor"],reference["loading_factor"],
                               rel_tol=8*np.finfo(float).eps,abs_tol=0.)):
                raise ValueError(f"Spectral condition mismatch: {key}; loading {other['loading_factor']} vs {reference['loading_factor']}")
        images={name:integrate([case[name] for case in aligned]) for name in ("observed","clean","dust_source")}
        replicates=[integrate([case["replicates"][j] for case in aligned]) for j in range(len(reference["seeds"]))]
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
            per_seed=[]
            for seed,replicate in zip(reference["seeds"],replicates):
                arrays[f"{prefix}_seed{seed}_observed"]=replicate[ci]
                _,m=cloud_maps(replicate[ci],bg,first["configuration"]["imaging"]["analyzer_angles_deg"])
                per_seed.append({"seed":seed,**m})
            result["channels"].append({"channel":channel,"array_prefix":prefix,**metrics,
                "dust_source_nonphysical_pixels":int(np.count_nonzero(
                    (source[...,0]<0)|(np.linalg.norm(source[...,1:],axis=-1)>source[...,0]))),
                "replicates":per_seed,
                "pilot_precision":rejection_precision(per_seed,target_halfwidth_pp=.1)})
        report["conditions"].append(result)
        print(json.dumps({"mode":mode,"profile":profile,"radiation_component":report["radiation_component"],"illumination_spectrum":illumination_spectrum["kind"],
              "view":reference["view"]["name"],"reference_tau":key[1],"illumination":key[2],"scenario":key[3],
              "channels":[{"channel":ch["channel"],"unfiltered_radiance_sum":ch["unfiltered_radiance_sum"],
                "analyzers":ch["analyzers"],"pilot_precision":ch["pilot_precision"]} for ch in result["channels"]]},allow_nan=False),flush=True)
    np.savez_compressed(output/"band_stokes.npz",**arrays)
    (output/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"mode":mode,"profile":profile,"conditions":len(report["conditions"]),
                      "channels":response["channels"],"scope":response["scope"]}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--mode",choices=("visible","thermal"),required=True)
    p.add_argument("--profile",choices=("cloud_screen","cloud_dense","cloud_scatter_screen","cloud_scatter_dense","cloud_diffuse_dense"),required=True)
    p.add_argument("--solar-reference",type=Path,help="Verified TSIS-1 acquisition directory; external scattering only")
    args=p.parse_args()
    run(args.root,args.output,args.mode,args.profile,solar_reference=args.solar_reference)
