"""Configure an explicit native OpenFOAM dust replay of an existing carrier plume.

Uses the Foundation functions subSolverTime interface, clouds fvModel and
coneInjection. No flow, particle integrator or emission law is implemented here.
Run only in a disposable copy of a verified reconstructed carrier case.
"""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
from scripts.source_acquisition import read_bounded_file


def positive(value):
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or value<=0:
        raise ValueError("Expected a finite positive physical quantity")
    return float(value)


def vector(value):
    if not isinstance(value,list) or len(value)!=3 or any(isinstance(x,bool) or not isinstance(x,(int,float)) or not math.isfinite(x) for x in value):
        raise ValueError("Expected a finite three-vector")
    return tuple(map(float,value))


def foam_vector(v):
    return "("+" ".join(format(x,".17g") for x in v)+")"


def expand_size_distribution(config, *, bins_per_band=None):
    """Discretize explicit mass fractions in log diameter, conserving source mass.

    Each native injector remains fixed-size. Parcel rate is apportioned equally
    by component, independently of the physical number and mass fractions.
    """
    from copy import deepcopy
    from math import fsum, exp, log, isclose
    result=deepcopy(config)
    distribution=result.pop("size_distribution",None)
    if distribution is None:
        return result
    if bins_per_band is None:
        bins_per_band=distribution.get("bins_per_band",8)
    if type(bins_per_band) is not int or not 1 <= bins_per_band <= 128:
        raise ValueError("Require 1–128 bins per mass band")
    bands=distribution["bands"]
    fractions=[positive(b["mass_fraction"]) for b in bands]
    if not isclose(fsum(fractions),1.,rel_tol=0.,abs_tol=1e-12):
        raise ValueError("Mass fractions must sum to one")
    components=[]
    previous=None
    for band,fraction in zip(bands,fractions):
        low,high=positive(band["lower_m"]),positive(band["upper_m"])
        if low>=high or (previous is not None and low!=previous):
            raise ValueError("Require contiguous increasing diameter bands")
        previous=high
        for i in range(bins_per_band):
            diameter=exp(log(low)+(log(high)-log(low))*(i+.5)/bins_per_band)
            components.append((diameter,fraction/bins_per_band))
    sources=[]
    for item in result["sources"]:
        if "diameter_m" in item:
            raise ValueError("Distribution sources cannot also specify diameter")
        flux=positive(item["mass_flux_kg_s"])
        rate=positive(item["parcels_per_second"])
        for diameter,fraction in components:
            sources.append({**item,"diameter_m":diameter,
                            "mass_flux_kg_s":flux*fraction,
                            "parcels_per_second":rate/len(components)})
    result["sources"]=sources
    result["size_distribution_provenance"]={**distribution,"bins_per_band":bins_per_band}
    return result


def refine_parcel_rate(config, factor):
    """Increase computational sampling, without changing any physical source.

    The native injector recomputes parcel multiplicity from the unchanged
    mass flow and size. A factor is an experimental numerical control, not
    a change to particle number flux or the prescribed entrainment model.
    """
    from copy import deepcopy
    if type(factor) is not int or factor<1:
        raise ValueError("Require a positive integer parcel-rate factor")
    injections(config)
    refined=deepcopy(config)
    for item in refined["sources"]:
        item["parcels_per_second"]=positive(item["parcels_per_second"])*factor
    _,mass=injections(config)
    _,refined_mass=injections(refined)
    if refined_mass!=mass:
        raise ArithmeticError("Parcel refinement changed physical source mass")
    return refined


def injections(config):
    """One native injector per explicit size-resolved source flux."""
    end=positive(config["end_time_s"])
    dt=positive(config["delta_t_s"])
    interval=positive(config["write_interval_s"])
    if not dt<=interval<=end:
        raise ValueError("Invalid time controls")
    positive(config["air_density_kg_m3"])
    positive(config["particle_density_kg_m3"])
    models=[]
    expected_mass=0.
    sources=config["sources"]
    if not isinstance(sources,list) or not sources:
        raise ValueError("Require explicit source locations and size-resolved fluxes")
    for i,s in enumerate(sources):
        location=vector(s["position_m"])
        velocity=vector(s["velocity_m_s"])
        speed=positive(math.hypot(*velocity))
        direction=tuple(v/speed for v in velocity)
        start=s["start_s"]
        if isinstance(start,bool) or not isinstance(start,(int,float)) or not math.isfinite(start) or start<0:
            raise ValueError("Invalid injection start")
        duration=positive(s["duration_s"])
        if start+duration>end:
            raise ValueError("Injection exceeds replay time")
        diameter=positive(s["diameter_m"])
        flux=positive(s["mass_flux_kg_s"])
        pps=positive(s["parcels_per_second"])
        # Native constant size/rate source; no invented entrainment closure.
        models.append(f"""source{i}
        {{
            type coneInjection;
            SOI {start:.17g};
            duration {duration:.17g};
            parcelsPerSecond {pps:.17g};
            massFlowRate {flux:.17g};
            uniformParcelSize volume;
            sizeDistribution {{ type fixedValue; value {diameter:.17g}; }}
            position {foam_vector(location)};
            direction {foam_vector(direction)};
            thetaInner 0;
            thetaOuter 0;
            injectionMethod point;
            flowType constantVelocity;
            Umag {speed:.17g};
        }}""")
        expected_mass+=flux*duration
    return "{\n"+"\n".join(models)+"\n}", expected_mass


def foam_dictionary_path(upstream, appbin):
    upstream=Path(upstream).resolve(strict=True)
    appbin=Path(appbin)
    if not appbin.is_absolute():
        raise ValueError("Require absolute OpenFOAM application directory")
    executable=(appbin/"foamDictionary").resolve(strict=True)
    if not executable.is_relative_to(upstream) or not executable.is_file() or not os.access(executable,os.X_OK):
        raise ValueError("Untrusted foamDictionary executable")
    return str(executable)


def configure(case, source, carrier_time, upstream, *, parcel_rate_factor=1):
    from hashlib import sha256
    raw=read_bounded_file(source,max_bytes=1024**2)
    original=json.loads(raw)
    config=refine_parcel_rate(expand_size_distribution(original),parcel_rate_factor)
    canonical_digest=sha256(raw).hexdigest()
    if parcel_rate_factor!=1 or "size_distribution" in original:
        raw=json.dumps(config,indent=2,allow_nan=False).encode()+b"\n"
    foam_dictionary=foam_dictionary_path(upstream,os.environ["FOAM_APPBIN"])
    models,expected=injections(config)
    carrier=positive(carrier_time)
    carrier_dir=case/format(carrier,"g")
    # Require native reconstructed fields; never generate a substitute wind.
    for name in ("U","p","k","omega","nut"):
        if not any((carrier_dir/(name+suffix)).is_file() for suffix in ("",".gz")):
            raise FileNotFoundError(carrier_dir/name)
    if (case/"constant/cloudProperties").exists() or (case/"dust-source.json").exists():
        raise FileExistsError("Require an unused carrier case copy")
    template=upstream/"tutorials/incompressibleFluid/mixerVesselHorizontal2DParticles"
    for name in ("cloudProperties","g"):
        shutil.copyfile(template/"constant"/name,case/"constant"/name)
    # The carrier is steady SIMPLE; the native functions module constructs a
    # transient movingMesh solver that requires PIMPLE even with frozen fields.
    # Reuse the installed functions tutorial dictionary, not a second solver policy.
    for name in ("functions","fvSolution"):
        shutil.copyfile(template/"system"/name,case/"system"/name)
    subprocess.run([foam_dictionary,str(case/"system/fvSolution"),"-entry","PIMPLE","-value"],check=True,timeout=60)
    def set_entry(file,key,value):
        subprocess.run([foam_dictionary,str(case/file),"-entry",key,"-set",str(value)],check=True,timeout=60)
    cloud="constant/cloudProperties"
    # Reuse native momentumCloud runtime registration name "cloud".
    set_entry(cloud,"type","cloud")
    set_entry(cloud,"solution","{ coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3; interpolationSchemes { rho cell; U cellPoint; mu cell; } integrationSchemes { U analytical; } }")
    set_entry(cloud,"constantProperties",f"{{ rho0 {config['particle_density_kg_m3']:.17g}; }}")
    set_entry(cloud,"subModels",f"""{{ particleForces {{ sphereDrag; gravity; }}
        injectionModels {models}
        dispersionModel stochasticDispersionRAS;
        patchInteractionModel localInteraction;
        localInteraction {{ patches {{ "(ground|wall|body|frontWheels|rearWheels)" {{ type stick; }} "(inlet|freestream)" {{ type escape; }} }} writeFields true; }}
        stochasticCollisionModel none;
        surfaceFilmModel none;
    }}""")
    set_entry("constant/g","value","(0 0 -9.81)")
    set_entry("constant/physicalProperties","rho",config["air_density_kg_m3"])
    set_entry("system/fvSchemes","ddtSchemes/default","Euler")
    control="system/controlDict"
    for key,value in (("solver","functions"),("subSolver","incompressibleFluid"),
                      ("subSolverTime",carrier),("startFrom","startTime"),("startTime",0),
                      ("stopAt","endTime"),("endTime",config["end_time_s"]),
                      ("deltaT",config["delta_t_s"]),("writeControl","runTime"),
                      ("writeInterval",config["write_interval_s"]),("purgeWrite",0),
                      ("adjustTimeStep","no")):
        set_entry(control,key,value)
    (case/"dust-source.json").write_bytes(raw)
    (case/"parcel-refinement.json").write_text(json.dumps({
        "canonical_source_sha256":canonical_digest,
        "effective_source_sha256":sha256(raw).hexdigest(),
        "parcel_rate_factor":parcel_rate_factor,
        "expected_introduced_mass_kg":expected,
        "carrier_time":carrier,
        "physical_source_unchanged":True
    },indent=2,allow_nan=False)+"\n")
    print(json.dumps({"scope":"prescribed-source frozen RANS carrier replay, not calibrated entrainment",
                      "carrier_time":carrier,"expected_introduced_mass_kg":expected,
                      "source_count":len(config["sources"]),"deposition":"native stick; retain active field for airborne optics"}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case",type=Path,required=True)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--carrier-time",type=float,required=True)
    p.add_argument("--parcel-rate-factor",type=int,default=1)
    args=p.parse_args()
    configure(args.case.resolve(),args.source.resolve(),args.carrier_time,Path(os.environ["WM_PROJECT_DIR"]),
              parcel_rate_factor=args.parcel_rate_factor)
