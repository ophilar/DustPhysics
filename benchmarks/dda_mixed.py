"""Fixed-geometry mixed-material native ADDA spectral experiment.

Refractive indices in the synthetic experiment are intentionally held constant
across wavelengths. This isolates size-parameter and phase effects rather than
claiming a physically measured dispersion law.
"""
import argparse,json,hashlib
from pathlib import Path
from math import isfinite
from dustphysics.scattering import SphereCase
from .dda_cluster import benchmark

def constituent_cases(base_radius_m,wavelength_m,materials):
    """Explicit refractive indices for each material at this wavelength."""
    if len(materials)!=2:
        raise ValueError("Require exactly two material samples")
    return tuple(SphereCase(base_radius_m*scale,wavelength_m,*materials[domain])
                 for scale,domain in ((.8,0),(1.,1),(.9,0),(1.,1)))

def spectral_benchmark(executable,source,output,angular_input,*,samples,material_provenance=None):
    source=Path(source)
    data=json.loads(source.read_text())
    base=SphereCase(**data["case"])
    samples=tuple(samples)
    if len(samples)<2 or len({row["wavelength_m"] for row in samples})!=len(samples):
        raise ValueError("Require at least two distinct explicit wavelength samples")
    for row in samples:
        if not isfinite(row["wavelength_m"]) or row["wavelength_m"]<=0:
            raise ValueError("Invalid wavelength")
    output=Path(output)
    output.mkdir(parents=True,exist_ok=False)
    report={"scope":"synthetic fixed geometry and fixed incidence; explicitly sampled optical indices",
            "source_solid_fraction":data["experiments"][2]["solid_fraction"],
            "samples":list(samples),"material_provenance":material_provenance,
            "results":[],"accepted":False}
    geometry_hashes=None
    for index,row in enumerate(samples):
        cases=constituent_cases(base.radius_m,row["wavelength_m"],row["materials"])
        result=benchmark(executable,source,output/f"sample-{index}",angular_input,
              experiment_index=2,replicate_index=0,resolutions=(12,16,20),
              constituent_cases=cases)
        hashes=[attempt["geometry_sha256"] for attempt in result["attempts"]]
        if geometry_hashes is None:
            geometry_hashes=hashes
        elif hashes!=geometry_hashes:
            raise ArithmeticError("Geometry changed between spectral samples")
        final=result["attempts"][-1]
        cross=final["cross_sections_m2"]
        report["results"].append({"wavelength_m":row["wavelength_m"],
               "accepted":result["accepted"],"geometry_sha256":hashes,
               "cross_sections_m2":cross,
               "single_scattering_albedo":cross["scattering"]/cross["extinction"],
               "native_to_incoherent":cross["scattering"]/result["incoherent_scattering_m2"],
               "native_to_coherent":1+final["relative_to_coherent"],
               "max_material_volume_error":max(m["volume_relative_error"] for m in final["geometry"]["materials"]),
               "max_polarization_energy_residual":max(final["polarization_energy_balance_relative"].values()),
               "max_polarization_grid_difference":max(max(v) for v in final["polarization_successive_relative_errors"].values()),
               "reference_quadrature_error":result["quadrature_history"][-1]["coherent_successive_relative_error"]})
        (output/"spectrum.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    report["accepted"]=all(row["accepted"] for row in report["results"])
    (output/"spectrum.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"accepted":report["accepted"],"spectral_results":report["results"]},indent=2))
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("adda","source","output","angular-input","spectrum"):
        parser.add_argument("--"+name,required=True)
    parser.add_argument("--material-provenance")
    a=parser.parse_args()
    samples=json.loads(Path(a.spectrum).read_text())
    provenance=None
    if a.material_provenance:
        raw=Path(a.material_provenance).read_bytes()
        provenance=json.loads(raw)
        if provenance["samples"]!=samples:
            raise ValueError("Material provenance does not match spectrum samples")
        provenance["report_sha256"]=hashlib.sha256(raw).hexdigest()
    result=spectral_benchmark(a.adda,a.source,a.output,a.angular_input,samples=samples,
                              material_provenance=provenance)
    raise SystemExit(0 if result["accepted"] else 1)

if __name__=="__main__":
    main()
