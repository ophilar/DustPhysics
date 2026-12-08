"""Compare exact Mie mixtures with independent laboratory desert-dust polarization."""
import argparse
import json
from pathlib import Path
from math import cos, radians
from benchmarks.vehicle_dust import expand_size_distribution
from benchmarks.vehicle_population_sensitivity import source_counts
from dustphysics.phase import scattering_components_from_counts
from dustphysics.polarization import mueller_from_weights
from math import isfinite
from benchmarks.foam_pulse_optics import shortwave_samples
from scripts.source_acquisition import read_bounded_file, sha256_file


def linear_depolarization(matrix):
    """Parallel incident linear polarization, Gomez Martin et al. Eq. (2).

    Matrix is in the scattering plane with reciprocal F12=F21.
    Undefined co-polarized signal is represented by None, not zero.
    """
    intensity=float(matrix[0,0])
    if not isfinite(intensity) or intensity<=0:
        raise ValueError("Require positive F11")
    f12,f21,f22=(float(matrix[i,j])/intensity for i,j in ((0,1),(1,0),(1,1)))
    if not all(isfinite(x) and abs(x)<=1+1e-12 for x in (f12,f21,f22)):
        raise ValueError("Invalid normalized Mueller entries")
    if abs(f12-f21)>1e-3:
        raise ValueError("Require reciprocal random-orientation matrix")
    numerator=1-f22
    denominator=1+2*f12+f22
    if min(numerator,denominator)<-1e-12:
        raise ValueError("Negative analyzed intensity")
    return max(0.,numerator)/denominator if denominator>0 else None


def run(material, measured, legacy, broad, output):
    def read(p):
        return json.loads(read_bounded_file(p,max_bytes=1024**2))
    measurement=read(measured)
    backscatter=measurement["backscatter_linear_depolarization"]
    samples=shortwave_samples(read(material),sorted({measurement["wavelength_nm"],*[row["wavelength_nm"] for row in backscatter]}))
    samples={round(s.wavelength_m*1e9):s for s in samples}
    old,new=read(legacy),read(broad)
    models={"historical":old,**{f"broad_{n}":expand_size_distribution(new,bins_per_band=n)
                                 for n in (4,6,8,16,32)}}
    ref=measurement["minus_f12_over_f11"]
    report={"scope":"Side- and backscattering laboratory comparison; material and size distributions are unmatched, not a morphology-only attribution.",
            "measurement":measurement,"measured_ideal_max_rejection_percent":50*(1+abs(ref)),
            "sources":{str(p):sha256_file(p) for p in (material,measured,legacy,broad)},"models":{}}
    for name,config in models.items():
        counts=source_counts(config)
        matrices={}
        for wavelength,sample in samples.items():
            angles=sorted({row["angle_deg"] for row in backscatter if row["wavelength_nm"]==wavelength}
                          |({measurement["angle_deg"]} if wavelength==measurement["wavelength_nm"] else set()))
            weighted=scattering_components_from_counts(counts,sample)
            model=mueller_from_weights(sample.wavelength_m,weighted,
                [cos(radians(angle)) for angle in angles],time_convention="+")
            for i,angle in enumerate(angles):
                matrices[(wavelength,angle)]=model.phase_matrix_sr_inv[:,:,i]
        matrix=matrices[(measurement["wavelength_nm"],measurement["angle_deg"])]
        pol=-float(matrix[1,0]/matrix[0,0])
        f22=float(matrix[1,1]/matrix[0,0])
        rows=[]
        for observed in backscatter:
            ratio=linear_depolarization(matrices[(observed["wavelength_nm"],observed["angle_deg"])])
            rows.append({"reference":observed,"predicted":ratio,
                         "difference":None if ratio is None else ratio-observed["ratio"]})
        report["models"][name]={"minus_f12_over_f11":pol,
            "difference_from_measured":pol-ref,
            "ideal_max_rejection_percent":50*(1+abs(pol)),
            "f22_over_f11":f22,"f22_difference_from_measured":f22-measurement["f22_over_f11"],
            "backscatter_linear_depolarization":rows}
    with output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("material","measured","legacy","broad","output"):
        p.add_argument("--"+flag,type=Path,required=True)
    args=p.parse_args()
    run(args.material,args.measured,args.legacy,args.broad,args.output)
