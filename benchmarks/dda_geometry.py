"""Native single-particle and two-body interaction comparison."""
import argparse
from dataclasses import asdict
from pathlib import Path
from math import pi
import json
from importlib.metadata import version
import numpy as np
import miepython
from dustphysics.scattering import SphereCase, mie_sphere, discrepancy
from dustphysics.dda_geometry import AxisymmetricGeometry,native_geometry,normalized_intensity

def benchmark(executable, output):
    output = Path(output).resolve()
    output.mkdir(parents=True,exist_ok=False)
    # Subwavelength, absorbing synthetic material. The pair has the same
    # total material volume as the equivalent sphere, but two smaller spheres.
    case = SphereCase(1e-7,5.5e-7,1.5,.01)
    constituent = SphereCase(case.radius_m/2**(1/3),case.wavelength_m,case.n,case.k)
    single = mie_sphere(constituent)
    independent = {k:2*pi*constituent.radius_m**2*v for k,v in asdict(single).items()}
    report = {"case":asdict(case),"constituent":asdict(constituent),
              "independent_pair_cross_sections_m2":independent,
              "miepython":version("miepython"),"attempts":[],
              "scope":"fixed orientation; native ADDA Mueller convention; empirical grid comparison",
              "accepted":False}
    geometries = (("sphere",None),("prolate",AxisymmetricGeometry("ellipsoid",1.5)),
                  ("pair",AxisymmetricGeometry("bisphere",1.25)))
    previous = {}
    for grid in (16,24,32):
        for name,geometry in geometries:
            eff,theta,matrix = native_geometry(case,geometry,grid,executable,
                         output/f"{name}-{grid}",intervals=180,residual_exponent=8,
                         timeout_seconds=180)
            mu,intensity = normalized_intensity(theta,matrix)
            row = {"name":name,"grid":grid,"geometry":asdict(geometry) if geometry else "sphere",
                   "efficiencies":asdict(eff),"cross_sections_m2":{
                    key:pi*case.radius_m**2*v for key,v in asdict(eff).items()}}
            if name=="sphere":
                ref = mie_sphere(case)
                row["efficiency_errors"],row["efficiency_accepted"] = discrepancy(eff,ref,.002,.03)
                expected = miepython.i_unpolarized(complex(case.n,-case.k),
                        2*pi*case.radius_m/case.wavelength_m,mu,norm="one")
                row["angular_l1_error"] = float(2*pi*np.trapezoid(np.abs(intensity-expected),mu))
            if name=="pair":
                row["interaction_relative_difference"] = {
                    key:(row["cross_sections_m2"][key]-value)/value for key,value in independent.items()}
            if name in previous:
                old,old_intensity = previous[name]
                row["successive_efficiency_errors"],row["successive_efficiency_accepted"] = discrepancy(eff,old,.002,.05)
                row["successive_angular_l1"] = float(2*pi*np.trapezoid(np.abs(intensity-old_intensity),mu))
            previous[name]=(eff,intensity)
            report["attempts"].append(row)
            (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    final = report["attempts"][-3:]
    report["accepted"] = all(row["successive_efficiency_accepted"] and row["successive_angular_l1"]<=.05 for row in final) and final[0]["efficiency_accepted"] and final[0]["angular_l1_error"]<=.03
    (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"accepted":report["accepted"],"final":final},indent=2))
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--adda",required=True)
    p.add_argument("--output",required=True)
    args=p.parse_args()
    raise SystemExit(0 if benchmark(args.adda,args.output)["accepted"] else 1)
