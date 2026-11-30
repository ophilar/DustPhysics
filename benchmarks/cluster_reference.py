"""Reproducible finite-cluster correlation experiment, not a calibrated dust ensemble."""
import argparse
import json
from pathlib import Path
from dataclasses import asdict
from importlib.metadata import version
from math import pi
import numpy as np
from dustphysics.scattering import SphereCase
from dustphysics.cluster_reference import rotational_average

def experiment(case, count, solid_fraction, seed, replicates, max_attempts):
    """Sample hard-sphere configurations by sequential rejection in a cube.

    This is a specified non-equilibrium sampling law, not equilibrium hard
    spheres. Boundaries are hard walls. Fail on exhausted placement budget.
    """
    if count<2 or not 0<solid_fraction<1 or replicates<2 or max_attempts<count:
        raise ValueError("Invalid finite-cluster experiment settings")
    rng=np.random.default_rng(seed)
    side=(count*4*pi*case.radius_m**3/(3*solid_fraction))**(1/3)
    r=case.radius_m
    if side<=2*r:
        raise ValueError("Cube cannot contain sphere")
    mu=np.linspace(-1,1,1025)
    rows=[]
    for _ in range(replicates):
        centers=[]
        for attempt in range(max_attempts):
            candidate=rng.uniform(r,side-r,size=3)
            if not centers or np.all(np.linalg.norm(np.asarray(centers)-candidate,axis=1)>=2*r):
                centers.append(candidate)
            if len(centers)==count:
                break
        if len(centers)!=count:
            raise RuntimeError("Hard-sphere placement budget exhausted")
        incoherent,coherent=rotational_average(case,centers,mu,max_pairs=count*(count-1)//2)
        integral=lambda values:float(2*pi*np.trapezoid(values,mu))
        rows.append({"centers_m":np.asarray(centers).tolist(),"attempts":attempt+1,
                     "scattering_ratio":integral(coherent)/integral(incoherent),
                     "backscatter_ratio":float(coherent[0]/incoherent[0])})
    return {"solid_fraction":solid_fraction,"side_m":side,"replicates":rows,
            "mean_scattering_ratio":float(np.mean([row["scattering_ratio"] for row in rows])),
            "sample_sd_scattering_ratio":float(np.std([row["scattering_ratio"] for row in rows],ddof=1))}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    case=SphereCase(1e-7,5.5e-7,1.5,.01)
    config={"count":16,"seed":42,"replicates":16,"max_attempts":100000}
    result={"scope":"synthetic hard-wall sequential nonoverlap ensemble; uncoupled coherent reference only",
            "case":asdict(case),"configuration":config,
            "packages":{name:version(name) for name in ("numpy","scipy","miepython")},
            "experiments":[experiment(case,solid_fraction=f,**config) for f in (.001,.01,.05)]}
    with a.output.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
    print(json.dumps([{k:v for k,v in row.items() if k!="replicates"} for row in result["experiments"]],indent=2))

if __name__=="__main__":
    main()
