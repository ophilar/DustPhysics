"""Native dry-solid thermoCloud qualification on the upstream parcelInBox case.

A stationary 100 µm sphere in a prescribed 300 K dilute carrier, initially
1 K hotter. This small contrast admits an independent near-constant-coefficient
convection reference. No calibrated dust properties or wake are claimed.
"""
import argparse
import json
from math import isclose, pi, sqrt
from pathlib import Path
from subprocess import run

from dustphysics.particles import Gas, Sphere, convection_relaxation_reference
from scripts.source_acquisition import sha256_file

GAS_K=300.
PARTICLE_K=301.
DIAMETER=100e-6
DENSITY=2650.
HEAT_CAPACITY=800.
CONDUCTIVITY=2.
DT=.0001
TIMES=(.01,.02,.03,.04,.05)
# Near-equilibrium qualification tolerance in kelvin, predeclared relative
# to the 1 K initial contrast. Covers the native surface-property correction,
# discrete injection step and VTK precision, not an empirical error guarantee.
MAX_ERROR_K=.02


def gas_reference():
    """Dry-air properties from the pinned parcelInBox JANAF/Sutherland table."""
    r=8314.46261815324/28.9596
    cp=r*sum(a*GAS_K**i for i,a in enumerate(
        (3.393,.000544363,-1.24622e-6,2.65579e-9,-1.35538e-12)))
    mu=1.67212e-6*sqrt(GAS_K)/(1+170.672/GAS_K)
    conductivity=mu*(1.32*(cp-r)+1.77*r)
    gas=Gas(GAS_K,mu,100000./(r*GAS_K),65e-9)
    return gas,conductivity


def reference(time):
    gas,k=gas_reference()
    return convection_relaxation_reference(Sphere(DIAMETER,DENSITY),gas,
        particle_k=PARTICLE_K,heat_capacity=HEAT_CAPACITY,
        particle_conductivity=CONDUCTIVITY,h_conv=2*k/DIAMETER,duration_s=time)


def configure(case, dictionary):
    case=Path(case)
    def set_entry(file,entry,value):
        run([str(dictionary),str(case/file),"-entry",entry,"-set",str(value)],
            check=True,timeout=60)
    cloud="constant/cloudProperties"
    particle=Sphere(DIAMETER,DENSITY)
    set_entry(cloud,"type","thermoCloud")
    set_entry(cloud,"solution/integrationSchemes/T","analytical")
    set_entry(cloud,"solution/integrationSchemes/U","analytical")
    set_entry(cloud,"constantProperties",
        f"{{ rho0 {DENSITY}; T0 {PARTICLE_K}; Cp0 {HEAT_CAPACITY}; }}")
    set_entry(cloud,"subModels/injectionModels/model1/massTotal",format(particle.mass,".17g"))
    set_entry(cloud,"subModels/injectionModels/model1/sizeDistribution/value",DIAMETER)
    set_entry(cloud,"subModels/compositionModel","singlePhaseMixture")
    set_entry(cloud,"subModels/singlePhaseMixture/phases","(solid { ash 1; })")
    # The upstream ash runtime type is only a provider for explicitly
    # overridden constant properties. No ash or quartz calibration is claimed.
    set_entry("constant/physicalProperties","solids",
        f"{{ ash {{ type ash; rho {DENSITY}; Cp {HEAT_CAPACITY}; kappa {CONDUCTIVITY}; }} }}")
    for field,value in (("T",GAS_K),("air",1.),("H2O",0.)):
        path="0/"+field
        for key in ("internalField","boundaryField/inlet/value","boundaryField/outlet/inletValue"):
            set_entry(path,key,f"uniform {value}")
    set_entry("0/U","boundaryField/inlet/value","uniform (0 0 0)")
    set_entry("constant/g","value","(0 0 0)")
    control="system/controlDict"
    for key,value in (("endTime",TIMES[-1]),("deltaT",DT),("writeControl","runTime"),
                      ("writeInterval",TIMES[0]),("adjustTimeStep","no"),
                      ("writePrecision",12),("timePrecision",8)):
        set_entry(control,key,value)


def check_temperature(temperature, time, previous):
    expected=reference(time)["temperature_k"]
    if not GAS_K<=temperature<=previous or abs(temperature-expected)>MAX_ERROR_K:
        raise ValueError(f"Native cooling fails reference at {time}: {temperature} vs {expected}")
    return expected


def audit(case, output):
    from benchmarks.foam_pulse_optics import snapshot_paths
    from dustphysics.coupling import read_foam_inventory, UniformGrid, MaterialSample
    from dustphysics.thermal import parcel_thermal_optics, planck_wavelength
    case=Path(case)
    paths=snapshot_paths(case,TIMES)
    grid=UniformGrid((0.,0.,0.),(.1,.1,.01),(1,1,1))
    sample=MaterialSample(10e-6,1.5,.1) # declared optical fixture, not measured mineral
    previous=PARTICLE_K
    rows=[]
    for time,path in paths.items():
        parcels,rhos,flags=read_foam_inventory(path,require_temperature=True)
        if len(parcels)!=1 or flags!=(1,):
            raise ValueError("Require exactly one airborne native solid parcel")
        p=parcels[0]
        if not all(isclose(a,b,rel_tol=1e-5) for a,b in
                   ((p.diameter_m,DIAMETER),(p.multiplicity,1.),(rhos[0],DENSITY))):
            raise ValueError("Native solid mass/diameter changed")
        if sqrt(sum(u*u for u in p.velocity_m_s))>1e-6:
            raise ValueError("Stationary thermal reference acquired material slip")
        expected=check_temperature(p.temperature_k,time,previous)
        previous=p.temperature_k
        cells,sources=parcel_thermal_optics(parcels,grid,[sample])
        index,=cells
        absorption=cells[index][0].absorption_m_inv
        j=sources[index][sample.wavelength_m]
        if not isclose(j,absorption*planck_wavelength(sample.wavelength_m,p.temperature_k),
                       rel_tol=1e-12):
            raise ValueError("Native T-to-emission closure disagrees with LTE")
        rows.append({"time_s":time,"snapshot_sha256":sha256_file(path),
                     "temperature_k":p.temperature_k,"reference_k":expected,
                     "absolute_error_k":abs(p.temperature_k-expected),
                     "particle_sensible_energy_change_j":
                         p.multiplicity*Sphere(p.diameter_m,rhos[0]).mass*HEAT_CAPACITY*
                         (p.temperature_k-PARTICLE_K),
                     "absorption_m_inv":absorption,"emissivity_w_m4_sr":j})
    if not previous<PARTICLE_K or rows[-1]["emissivity_w_m4_sr"]>=rows[0]["emissivity_w_m4_sr"]:
        raise ValueError("Native cooling/emission trend missing")
    report={"passed":True,"scope":"one-way dry-solid native convection and LTE export fixture; not coupled gas energy or wake qualification",
            "native_log_sha256":sha256_file(case/"log.foamRun"),
            "reference":reference(0.),"max_error_k":MAX_ERROR_K,"frames":rows}
    with Path(output).open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("configure","audit"))
    p.add_argument("--case",type=Path,required=True)
    p.add_argument("--dictionary",type=Path)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    if args.mode=="configure":
        if args.dictionary is None:
            p.error("Require native foamDictionary")
        configure(args.case,args.dictionary)
    else:
        if args.output is None:
            p.error("Require new audit output")
        print(json.dumps(audit(args.case,args.output),indent=2))


if __name__=="__main__":
    main()
