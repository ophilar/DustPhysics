"""Profile actual certified scalar APIs at a fixed accuracy budget."""
import cProfile
from collections import Counter
import json
from math import nextafter, inf
import pstats
from statistics import median
from time import perf_counter

from flint import ctx
from dustphysics.particles import Gas, Sphere
from dustphysics.certified_particles import collision_enclosure
from dustphysics.certified_thermal import planck_enclosure

TARGET=80
MAX_BITS=256
SIZE=64
REPEATS=7

def workloads():
    gas=Gas(300.,1.85e-5,1.2,66e-9)
    particles=[Sphere((1+i/8)*1e-6,2690.) for i in range(SIZE)]
    pairs=[(p,Sphere(nextafter(p.diameter,inf) if i%2 else 2*p.diameter,p.density))
           for i,p in enumerate(particles)]
    waves=[(8+i/16)*1e-6 for i in range(SIZE)]
    temperatures=[(300.+i/4,nextafter(300.+i/4,inf)) for i in range(SIZE)]
    return {
        "collision":lambda budget:[collision_enclosure(a,b,gas,9.81,**budget) for a,b in pairs],
        "thermal":lambda budget:[planck_enclosure(w,hot,reference_k=cold,**budget)
                                 for w,(cold,hot) in zip(waves,temperatures)],
    }

def validate(results,reference):
    with ctx.workprec(MAX_BITS):
        for (_, *values),(_, *expected) in zip(results,reference,strict=True):
            for value,ref in zip(values,expected,strict=True):
                if not value.is_finite() or not (value.is_zero() or value.rel_accuracy_bits()>=TARGET):
                    raise ArithmeticError("Accuracy requirement not met")
                if not value.overlaps(ref):
                    raise ArithmeticError("Inconsistent enclosures")

def main():
    report={"relative_target_bits":TARGET,"batch_size":SIZE,"repetitions":REPEATS,"workloads":{}}
    for name,run in workloads().items():
        reference=run(dict(target_bits=TARGET,initial_bits=MAX_BITS,max_bits=MAX_BITS))
        trials=[]
        for start in (32,64,128,256):
            budget=dict(target_bits=TARGET,initial_bits=start,max_bits=MAX_BITS)
            times=[]
            for _ in range(REPEATS):
                t=perf_counter()
                result=run(budget)
                times.append(perf_counter()-t)
                validate(result,reference)
            profiler=cProfile.Profile()
            profiler.runcall(run,budget)
            stats=pstats.Stats(profiler)
            hot=[{"function":f"{file}:{line}:{func}","calls":nc,"self_seconds":tt,"cumulative_seconds":ct}
                 for (file,line,func),(_,nc,tt,ct,_) in
                 sorted(stats.stats.items(),key=lambda row:row[1][2],reverse=True)[:12]]
            trials.append({"initial_bits":start,"median_seconds_per_call":median(times)/SIZE,
                           "final_precision_counts":dict(Counter(r[0] for r in result)),
                           "profile_top_self_time":hot})
        report["workloads"][name]=trials
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()
