"""Mixed-material, unequal-size native ADDA comparison on a fixed source subset."""
import argparse,json
from pathlib import Path
from dustphysics.scattering import SphereCase
from .dda_cluster import benchmark

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("adda","source","output","angular-input"):
        parser.add_argument("--"+name,required=True)
    a=parser.parse_args()
    data=json.loads(Path(a.source).read_text())
    base=SphereCase(**data["case"])
    # All radii are at most the source hard-sphere radius; the subset cannot
    # introduce overlap. Material choices are hypothetical, not dust data.
    cases=tuple(SphereCase(base.radius_m*scale,base.wavelength_m,n,k)
                for scale,n,k in ((.8,1.5,.01),(1.,1.7,.04),(.9,1.5,.01),(1.,1.7,.04)))
    result=benchmark(a.adda,a.source,a.output,a.angular_input,experiment_index=2,
           replicate_index=0,resolutions=(12,16,20),constituent_cases=cases)
    raise SystemExit(0 if result["accepted"] else 1)

if __name__=="__main__":
    main()
