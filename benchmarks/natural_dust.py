"""Source-dependent dust optical sensitivity using published shortwave retrievals.

Uses nominal effective indices of dry airborne dust samples, not separate
mineral constituents. The spectral-average n is intentionally held constant.
Neither inferred indices nor synthetic sphere sizes establish aerosol validation.
"""
import argparse,json,hashlib
from pathlib import Path
from dataclasses import asdict
from math import isfinite
from dustphysics.scattering import SphereCase,mie_sphere

def evaluate(source,output,radii_m):
    source=Path(source)
    raw=source.read_bytes()
    data=json.loads(raw)
    radii=tuple(radii_m)
    if not radii or len(set(radii))!=len(radii) or any(not isfinite(r) or r<=0 for r in radii):
        raise ValueError("Require distinct finite positive radii")
    wavelengths=data["wavelengths_nm"]
    if wavelengths!=[370,470,520,590,660,880,950]:
        raise ValueError("Unexpected published wavelength grid")
    samples=data["samples"]
    if len(samples)!=19 or len({s["name"] for s in samples})!=19:
        raise ValueError("Require all 19 unique source samples")
    rows=[]
    for sample in samples:
        if len(sample["k"])!=len(wavelengths):
            raise ValueError("Incomplete optical spectrum")
        n,sigma=sample["n_sw"],sample["sigma_n_sw"]
        if not isfinite(sigma) or sigma<0 or n-sigma<=0:
            raise ValueError("Invalid real-index uncertainty")
        for w,k in zip(wavelengths,sample["k"]):
            for radius in radii:
                # Report n-axis sensitivity, not a confidence interval: k
                # uncertainty and n/k retrieval covariance are not included.
                values=[]
                for label,index in (("nominal",n),("n_minus_sigma",n-sigma),("n_plus_sigma",n+sigma)):
                    eff=mie_sphere(SphereCase(radius,w*1e-9,index,k))
                    if eff.extinction<=0:
                        raise ArithmeticError("Nonpositive extinction")
                    values.append({"scenario":label,"n":index,"k":k,
                                   "efficiencies":asdict(eff),
                                   "single_scattering_albedo":eff.scattering/eff.extinction})
                rows.append({"source_sample":sample["name"],"radius_m":radius,"wavelength_nm":w,
                             "scenarios":values})
    report={"scope":"effective-index Mie sensitivity; synthetic monodisperse radii, not observed size distributions",
            "source":data["source"],"doi":data["doi"],"source_sha256":hashlib.sha256(raw).hexdigest(),
            "transcription":data["transcription"],"radii_m":radii,
            "n_treatment":"published spectral mean, held fixed; n ± reported sigma are sensitivity scenarios only",
            "results":rows}
    output=Path(output)
    with output.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
    print(json.dumps({"source_samples":len(samples),"wavelengths":len(wavelengths),
                      "radii":len(radii),"cases":len(rows),"mie_evaluations":3*len(rows)}))
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",required=True)
    p.add_argument("--output",required=True)
    p.add_argument("--radii-m",type=float,nargs="+",required=True)
    a=p.parse_args()
    evaluate(a.source,a.output,a.radii_m)
