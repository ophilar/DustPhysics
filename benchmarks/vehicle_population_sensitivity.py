"""Reproducible size and spectral sensitivity of single-scattered light.

This diagnostic uses the same native Mie closure and signed Stokes band
integration as the vehicle pipeline. It is not a prediction for dense clouds:
multiple scattering, settling, nonsphericity and real illumination are absent.
"""
import argparse
import json
from collections import defaultdict
from math import pi, fsum
from pathlib import Path

import numpy as np
from benchmarks.vehicle_dust import expand_size_distribution, injections
from benchmarks.foam_pulse_optics import shortwave_samples
from dustphysics.phase import scattering_components_from_counts
from dustphysics.polarization import mueller_from_weights
from dustphysics.cloud_acquisition import integrate_stokes, cloud_maps
from scripts.source_acquisition import read_bounded_file, sha256_file


def source_counts(config):
    """Number of particles per kg of prescribed source, not parcel counts."""
    injections(config)
    masses=defaultdict(float)
    for row in config["sources"]:
        masses[row["diameter_m"]]+=row["mass_flux_kg_s"]*row["duration_s"]
    total=fsum(masses.values())
    rho=config["particle_density_kg_m3"]
    return {d:m/total/(rho*pi*d**3/6) for d,m in masses.items()}


def stokes_at_angle(counts, sample, cosine):
    weighted=scattering_components_from_counts(counts,sample)
    model=mueller_from_weights(sample.wavelength_m,weighted,[cosine],time_convention="+")
    return model.differential_coefficient(1.)[:,0,0].reshape(1,1,4)


def run(shortwave, camera, legacy, broad, output):
    def read(path):
        return json.loads(read_bounded_file(path,max_bytes=1024**2))
    material,response=read(shortwave),read(camera)
    old,new=read(legacy),read(broad)
    nodes=response["wavelengths_nm"]
    if nodes!=list(range(400,701,5)):
        raise ValueError("Require the complete 5 nm visible response grid")
    samples=shortwave_samples(material,nodes)
    scenarios={"historical_two_size":old}
    scenarios.update({f"broad_{bins}_bins_per_band":expand_size_distribution(new,bins_per_band=bins)
                      for bins in (4,8,16,32)})
    report={"scope":__doc__,"angle_deg":90,"illumination":"flat relative spectral energy",
            "units":"differential scattering cross section per kg, m^2 kg^-1 sr^-1",
            "sources":{str(p):sha256_file(p) for p in (shortwave,camera,legacy,broad)},
            "scenarios":{}}
    for name,config in scenarios.items():
        counts=source_counts(config)
        frames=[stokes_at_angle(counts,sample,0.) for sample in samples]
        mono={}
        for w in (470,520,660):
            s=frames[nodes.index(w)][0,0]
            mono[str(w)]={"I":float(s[0]),"Q_over_I":float(s[1]/s[0]),
                          "ideal_max_rejection_percent":float(50*(1+abs(s[1]/s[0])))}
        bands={}
        for step in (5,10,20):
            idx=[i for i,w in enumerate(nodes) if (w-400)%step==0]
            integrated=integrate_stokes([samples[i].wavelength_m for i in idx],
                                        [frames[i] for i in idx],
                                        [response["response"][i] for i in idx])
            bands[str(step)]={channel:cloud_maps(frame,np.zeros_like(frame),[0,45,90,135])[1]
                              for channel,frame in zip(response["channels"],integrated)}
        report["scenarios"][name]={"diameter_count":len(counts),"monochromatic":mono,
                                    "band_metrics_by_step_nm":bands}
    with output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for flag in ("shortwave","camera","legacy","broad","output"):
        parser.add_argument("--"+flag,type=Path,required=True)
    args=parser.parse_args()
    run(args.shortwave,args.camera,args.legacy,args.broad,args.output)
