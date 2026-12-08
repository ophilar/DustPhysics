"""Compare exact Mie mixtures with independent laboratory desert-dust polarization."""
import argparse
import json
from pathlib import Path
from math import cos, radians
from benchmarks.vehicle_dust import expand_size_distribution
from benchmarks.vehicle_population_sensitivity import source_counts, stokes_at_angle
from benchmarks.foam_pulse_optics import shortwave_samples
from scripts.source_acquisition import read_bounded_file, sha256_file


def run(material, measured, legacy, broad, output):
    def read(p):
        return json.loads(read_bounded_file(p,max_bytes=1024**2))
    measurement=read(measured)
    sample,=shortwave_samples(read(material),[measurement["wavelength_nm"]])
    old,new=read(legacy),read(broad)
    models={"historical":old,**{f"broad_{n}":expand_size_distribution(new,bins_per_band=n)
                                 for n in (4,8,16,32)}}
    ref=measurement["minus_f12_over_f11"]
    report={"scope":"Single-angle laboratory comparison; material and size distributions are unmatched, not a morphology-only attribution.",
            "measurement":measurement,"measured_ideal_max_rejection_percent":50*(1+abs(ref)),
            "sources":{str(p):sha256_file(p) for p in (material,measured,legacy,broad)},"models":{}}
    for name,config in models.items():
        frame=stokes_at_angle(source_counts(config),sample,cos(radians(measurement["angle_deg"])))[0,0]
        pol=-float(frame[1]/frame[0])
        report["models"][name]={"minus_f12_over_f11":pol,
            "difference_from_measured":pol-ref,
            "ideal_max_rejection_percent":50*(1+abs(pol))}
    with output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("material","measured","legacy","broad","output"):
        p.add_argument("--"+flag,type=Path,required=True)
    args=p.parse_args()
    run(args.material,args.measured,args.legacy,args.broad,args.output)
