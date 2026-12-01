"""Finite-window coherent/diffuse diagnostic; not a bulk optical closure.

Identical isolated Mie spheres, a uniform rotation about the supplied common
origin and an equally weighted finite list of configurations. Orientations and
configurations are the specified ensemble, not an inferred equilibrium law.
"""
from math import pi
import numpy as np
from dustphysics.cluster_reference import rotational_average


def rotational_ensemble_moments(case, configurations_m, cosine, *, max_pairs):
    """Return differential cross sections (m²/sr) for this finite ensemble.

    E|A|² = |EA|² + E|A-EA|². The translation factor averaged over SO(3)
    is sinc(|q||r|). Positions must use a physically specified common origin;
    translating individual configurations changes their mean-field phase.
    This separates fluctuations of uncoupled amplitudes only, not coupled
    Maxwell fields or diffuse radiative transport in an infinite medium.
    max_pairs limits the total number of pair distances across configurations.
    """
    centers=np.asarray(configurations_m,dtype=np.float64)
    if centers.ndim!=3 or centers.shape[2]!=3 or min(centers.shape[:2])<1:
        raise ValueError("Require a nonempty ensemble of equal-size N x 3 configurations")
    replicates,count,_=centers.shape
    pairs=count*(count-1)//2
    if type(max_pairs) is not int or max_pairs<replicates*pairs:
        raise ValueError("Ensemble pair budget exceeded")
    mu=np.asarray(cosine,dtype=np.float64)
    total=None
    mean_factor=None
    for configuration in centers:
        incoherent,intensity=rotational_average(case,configuration,mu,max_pairs=pairs)
        q=(2*pi/case.wavelength_m)*np.sqrt(2*(1-mu))
        radii=np.linalg.norm(configuration,axis=1)
        if not np.all(np.isfinite(radii)):
            raise ValueError("Nonfinite distance from common rotation origin")
        factor=np.array([np.sum(np.sinc(k*radii/pi)) for k in q])
        if total is None:
            total=np.zeros_like(intensity)
            mean_factor=np.zeros_like(factor)
        total+=intensity/replicates
        mean_factor+=factor/replicates
    mean_field=(incoherent/count)*mean_factor**2
    diffuse=total-mean_field
    # Roundoff in sums and subtraction is not physical negative variance.
    allowance=64*np.finfo(float).eps*(replicates+count)*count*incoherent
    if (not np.all(np.isfinite(diffuse)) or np.any(diffuse < -allowance)):
        raise ArithmeticError("Finite-ensemble intensity violates variance nonnegativity")
    return incoherent,total,mean_field,np.maximum(diffuse,0)


def finite_size_experiment(case, *, counts, fractions, seeds, replicates,
                           max_attempts, max_total_pairs, coarse_points, max_points,
                           quadrature_tolerance):
    """Bounded sensitivity screen, with independent seed batches and bounded nested quadrature.

    The existing hard-wall sequential-rejection sampler also reports a
    legacy total-scattering integral; retain it as a cross-check. The
    estimands for each seed are separate finite-ensemble moments, not
    independent particle samples or a converged bulk closure.
    """
    from time import perf_counter
    from dataclasses import asdict
    from importlib.metadata import version
    from benchmarks.cluster_reference import experiment
    from dustphysics.scattering import mie_cross_sections

    counts,fractions,seeds=tuple(counts),tuple(fractions),tuple(seeds)
    if (not counts or not fractions or len(seeds)<2 or len(set(seeds))!=len(seeds)
            or any(type(n) is not int or n<2 for n in counts)
            or type(replicates) is not int or replicates<2
            or type(coarse_points) is not int or coarse_points<3
            or coarse_points%2!=1 or type(max_points) is not int
            or max_points<2*coarse_points-1 or not 0<quadrature_tolerance<1):
        raise ValueError("Invalid finite-size experiment configuration")
    # Worst-case geometry work includes the existing sampler and each
    # permitted refinement. Only new midpoints are evaluated after level one.
    levels=1
    points=coarse_points
    while 2*points-1<=max_points:
        points=2*points-1
        levels+=1
    pair_cost=(1+levels)*len(seeds)*len(fractions)*replicates*sum(n*(n-1)//2 for n in counts)
    if type(max_total_pairs) is not int or pair_cost>max_total_pairs:
        raise ValueError("Total experiment pair budget exceeded")
    exact_single=mie_cross_sections(case)[0][2]
    if not np.isfinite(exact_single) or exact_single<=0:
        raise ValueError("Positive finite isolated scattering required")
    started=perf_counter()
    results=[]
    actual_pair_cost=0
    for fraction in fractions:
        for count in counts:
            batches=[]
            for seed in seeds:
                raw=experiment(case,count,fraction,seed,replicates,max_attempts)
                # All cubes are centered at the same physical rotation origin.
                centers=np.array([row["centers_m"] for row in raw["replicates"]])
                centers-=raw["side_m"]/2
                rows=[]
                keys=("incoherent","total","mean_field","diffuse")
                batch_pairs=replicates*count*(count-1)//2
                actual_pair_cost+=batch_pairs # sampler reference
                points=coarse_points
                mu=np.linspace(-1,1,points)
                values=rotational_ensemble_moments(case,centers,mu,max_pairs=batch_pairs)
                actual_pair_cost+=batch_pairs
                normalization=2*pi/(count*exact_single)
                ratios=np.array([normalization*np.trapezoid(v,mu) for v in values])
                rows.append(dict(zip(keys,ratios.tolist()),angular_points=points))
                while 2*points-1<=max_points:
                    refined=2*points-1
                    spacing=2/(refined-1)
                    # Nested trapezoid identity: T(h/2)=T(h)/2+(h/2)Σf(mid).
                    # Do not recalculate already sampled angular nodes.
                    mid=-1+spacing*(2*np.arange(points-1)+1)
                    values=rotational_ensemble_moments(case,centers,mid,max_pairs=batch_pairs)
                    actual_pair_cost+=batch_pairs
                    next_ratios=ratios/2+normalization*spacing*np.array([np.sum(v) for v in values])
                    errors=dict(zip(keys,np.abs(next_ratios-ratios).tolist()))
                    rows.append(dict(zip(keys,next_ratios.tolist()),angular_points=refined))
                    ratios=next_ratios
                    points=refined
                    if max(*errors.values(),abs(ratios[0]-1))<=quadrature_tolerance:
                        break
                else:
                    raise ArithmeticError(
                        f"Angular quadrature budget exceeded: count={count}, "
                        f"fraction={fraction}, seed={seed}, points={points}, errors={errors}")
                if coarse_points==1025:
                    legacy_error=abs(rows[0]["total"]/rows[0]["incoherent"]-raw["mean_scattering_ratio"])
                    if legacy_error>1e-11:
                        raise ArithmeticError(f"Legacy total scattering mismatch: {legacy_error}")
                else:
                    legacy_error=None
                batches.append({"seed":seed,"source":raw,"angular_history":rows,
                                "successive_absolute_errors":errors,
                                "legacy_ratio_absolute_error":legacy_error})
            keys=("total","mean_field","diffuse")
            fine=[b["angular_history"][-1] for b in batches]
            results.append({"count":count,"solid_fraction":fraction,"batches":batches,
                            "batch_mean":{k:float(np.mean([v[k] for v in fine])) for k in keys},
                            "batch_range":{k:float(np.ptp([v[k] for v in fine])) for k in keys}})
    return {"scope":"finite-window uncoupled Mie, sequential hard-wall sampling; not a bulk closure",
            "case":asdict(case),"configuration":{"counts":counts,"fractions":fractions,
             "seeds":seeds,"replicates":replicates,"max_attempts":max_attempts,
             "max_total_pairs":max_total_pairs,"coarse_points":coarse_points,"max_points":max_points,
             "quadrature_tolerance":quadrature_tolerance},
            "pair_budget_charged":pair_cost,"actual_pair_evaluations":actual_pair_cost,
            "packages":{name:version(name) for name in ("numpy","scipy","miepython")},
            "elapsed_seconds":perf_counter()-started,"results":results}


def main():
    import argparse
    import hashlib
    import json
    from pathlib import Path
    from dustphysics.scattering import SphereCase
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    # Predeclared pilot, not a claimed representative mineral-dust sample.
    report=finite_size_experiment(SphereCase(1e-7,5.5e-7,1.5,.01),
        counts=(16,32,64),fractions=(.01,.05),seeds=(42,43),replicates=4,
        max_attempts=100000,max_total_pairs=260000,coarse_points=1025,max_points=16385,
        quadrature_tolerance=.002)
    root=Path(__file__).resolve().parents[1]
    sources=("benchmarks/cluster_statistics.py","benchmarks/cluster_reference.py",
             "dustphysics/cluster_reference.py","dustphysics/scattering.py")
    report["source_sha256"]={name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in sources}
    with args.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps([{k:v for k,v in row.items() if k!="batches"} for row in report["results"]],indent=2))


if __name__=="__main__":
    main()
