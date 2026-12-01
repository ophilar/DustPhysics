"""Compare one exact finite cluster with native coupled Maxwell scattering."""
import argparse,json,hashlib
from pathlib import Path
from dataclasses import asdict
import numpy as np
from dustphysics.scattering import SphereCase
from dustphysics.cluster_reference import integrated_cluster_reference
from dustphysics.dda_cluster import write_cluster_geometry,solve_cluster

def cross_section_grid_errors(current,prior,*,absorption_floor_fraction):
    """Relative errors, with an explicit extinction-scaled absorption floor.

    For absorption, denominator=max(|Cabs|, floor*Cext). Extinction and
    scattering retain their relative criterion. The floor is a numerical
    comparison scale, not an assumed physical absorption.
    """
    from math import isfinite
    current=np.asarray(current,dtype=float)
    prior=np.asarray(prior,dtype=float)
    if (current.shape!=(3,) or prior.shape!=(3,) or not np.all(np.isfinite(current))
        or not np.all(np.isfinite(prior)) or current[0]<=0 or current[2]<=0
        or not isfinite(absorption_floor_fraction) or absorption_floor_fraction<=0):
        raise ValueError("Invalid cross-section comparison")
    scale=np.abs(current)
    scale[1]=max(scale[1],absorption_floor_fraction*current[0])
    return (np.abs(current-prior)/scale).tolist()

def benchmark(executable,source,output,angular_input, *, experiment_index=-1,
              replicate_index=0, incident_axis=2, resolutions=(8,12,16),
              max_box_voxels=3000000, constituent_cases=None):
    angular_input=Path(angular_input).resolve()
    source=Path(source)
    data=json.loads(source.read_text())
    case=SphereCase(**data["case"])
    if incident_axis not in (0,1,2) or len(resolutions)<2 or any(type(r) is not int or r<4 for r in resolutions) or any(a>=b for a,b in zip(resolutions,resolutions[1:])):
        raise ValueError("Require explicit incident axis and increasing resolutions")
    row=data["experiments"][experiment_index]
    centers=np.asarray(row["replicates"][replicate_index]["centers_m"])
    cases=(case,)*len(centers) if constituent_cases is None else tuple(constituent_cases)
    if not cases or len(cases)>len(centers):
        raise ValueError("Require a nonempty explicit subset of sphere cases")
    centers=centers[:len(cases)]
    materials=tuple(dict.fromkeys((c.n,c.k) for c in cases))
    # Cyclic axis permutations preserve handedness and all pair distances.
    centers=np.roll(centers,2-incident_axis,axis=1).tolist()
    output=Path(output)
    output.mkdir(parents=True,exist_ok=False)
    quadrature=integrated_cluster_reference(cases,centers,
          max_pairs=len(centers)*(len(centers)-1)//2,
          initial_order=24,max_order=192,relative_tolerance=1e-5)
    reference=quadrature["coherent_uncoupled_scattering_m2"]
    report={"scope":"fixed orientation; synthetic finite cluster; not calibrated dust",
            "experiment_index":experiment_index,"replicate_index":replicate_index,
            "incident_axis_original":incident_axis,"resolutions":list(resolutions),
            "source_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
            "angular_input_sha256":hashlib.sha256(angular_input.read_bytes()).hexdigest(),
            "case":asdict(case),"constituent_cases":[asdict(c) for c in cases],
            "centers_m":centers,"solid_fraction":row["solid_fraction"] if constituent_cases is None else None,
            "source_solid_fraction":row["solid_fraction"],
            **quadrature,
            "attempts":[],"accepted":False}
    # Fixed declared numerical policy; a 5% grid gate at this floor
    # corresponds to absolute absorption variation <= 1e-8 Cext.
    absorption_floor_fraction=2e-7
    absorption_roundoff_fraction=1e-8
    report["absorption_floor_fraction"]=absorption_floor_fraction
    report["absorption_roundoff_fraction"]=absorption_roundoff_fraction
    prior=None
    prior_polarizations=None
    for resolution in resolutions:
        spacing=2*min(c.radius_m for c in cases)/resolution
        path=output/f"geometry-{resolution}.dat"
        geometry=write_cluster_geometry(path,cases,centers,spacing,
                                       max_voxels=100000,max_box_voxels=max_box_voxels)
        cross,polarizations=solve_cluster(cases[0],path,spacing,executable,
             output/f"run-{resolution}",timeout_seconds=600,angular_input=angular_input,
             return_polarizations=True,materials=materials,
             absorption_roundoff_fraction=absorption_roundoff_fraction)
        ext,absorption,sca=cross
        polarization_errors={name:abs(e-a-s)/e for name,(e,a,s) in polarizations.items()}
        current=np.array([ext,absorption,sca])
        evidence={"resolution":resolution,"geometry":geometry,
                  "geometry_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                  "cross_sections_m2":dict(zip(("extinction","absorption","scattering"),current.tolist())),
                  "energy_balance_relative":abs(ext-absorption-sca)/ext,
                  "polarization_cross_sections_m2":polarizations,
                  "polarization_energy_balance_relative":polarization_errors,
                  "relative_to_coherent":sca/reference-1}
        if prior is not None:
            evidence["successive_relative_errors"]=cross_section_grid_errors(
                current,prior,absorption_floor_fraction=absorption_floor_fraction)
            evidence["polarization_successive_relative_errors"]={
                name:cross_section_grid_errors(values,prior_polarizations[name],
                                     absorption_floor_fraction=absorption_floor_fraction)
                for name,values in polarizations.items()}
        if all(c.k==0 for c in cases):
            evidence["lossless_absorption_residual"]=max(abs(a)/e for e,a,s in polarizations.values())
        prior=current
        prior_polarizations=polarizations
        report["attempts"].append(evidence)
        (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    final=report["attempts"][-1]
    report["accepted"]=(final["geometry"]["volume_relative_error"]<=.03
        and max(m["volume_relative_error"] for m in final["geometry"]["materials"])<=.03
        and final["energy_balance_relative"]<=.01
        and max(final["polarization_energy_balance_relative"].values())<=.01
        and max(final["successive_relative_errors"])<=.05
        and max(max(v) for v in final["polarization_successive_relative_errors"].values())<=.05
        and ("lossless_absorption_residual" not in final or
             final["lossless_absorption_residual"]<=absorption_roundoff_fraction))
    (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"accepted":report["accepted"],"final":final},indent=2))
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("adda","source","output","angular-input"):
        p.add_argument("--"+name,required=True)
    a=p.parse_args()
    raise SystemExit(0 if benchmark(a.adda,a.source,a.output,a.angular_input)["accepted"] else 1)
