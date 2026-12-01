"""Macroscopic synthetic cloud scale benchmark; no explicit particle allocation."""
import argparse,json
from dataclasses import asdict
from pathlib import Path
from dustphysics.cloud_scale import (number_densities_from_mass_fractions,
                                    cloud_moments,homogeneous_optics)
from dustphysics.coupling import MaterialSample

def run(output):
    # Illustrative scenarios from the discussion: no observed distribution
    # or measured dust spectrum claimed.
    density=2650.
    sample=MaterialSample(550e-9,1.5,.01)
    scenarios=[]
    for concentration in (1e-5,1e-3):
        for diameter in (1e-7,1e-6,5e-6,1e-5):
            counts=number_densities_from_mass_fractions(concentration,density,{diameter:1.})
            row={"diameter_m":diameter,"moments":asdict(cloud_moments(counts,density,1e6)),
                 "size_classes":len(counts),"path_length_m":100.,
                 "optics":homogeneous_optics(counts,[sample],100.)}
            scenarios.append(row)
    report={"scope":"synthetic monodisperse uniform 100 m cube; independent scattering; direct transmission only",
            "material":asdict(sample),"density_kg_m3":density,"scenarios":scenarios}
    with Path(output).open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
    print(json.dumps(report,indent=2,allow_nan=False))
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True)
    a=p.parse_args()
    run(a.output)
