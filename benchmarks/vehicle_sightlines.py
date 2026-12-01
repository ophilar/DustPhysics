"""Evaluate explicit camera-to-target sightlines through a native dust snapshot.

Reuses existing VTK parcel reader, spatial Mie optical coupling, material
provenance and native VTK voxel intersections. This is direct transmission
only, not a polarized image or a verified vehicle-wake measurement.
"""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
from math import fsum, pi
from pathlib import Path

from benchmarks.foam_pulse_optics import spectrum
from dustphysics.coupling import UniformGrid, read_foam_cloud_with_density, spatial_optics
from dustphysics.transport import direct_spectral_sightline


def run(args):
    config=json.loads(args.config.read_text())
    grid=UniformGrid(**config["grid"])
    samples,provenance=spectrum(args.shortwave,args.longwave)
    parcels,rhos=read_foam_cloud_with_density(args.snapshot)
    moving,moving_rhos=read_foam_cloud_with_density(args.snapshot,moving_only=True)
    def mass(ps,ds):
        return fsum(p.multiplicity*pi/6*p.diameter_m**3*rho for p,rho in zip(ps,ds))
    cells=spatial_optics(moving,grid,samples)
    rays=[]
    for view in config["views"]:
        if any(v["name"]==view["name"] for v in rays):
            raise ValueError("Duplicate named sightline")
        ray=direct_spectral_sightline(grid,cells,[s.wavelength_m for s in samples],
                                     view["camera_m"],view["target_m"])
        rays.append({**view,**ray})
    if not rays:
        raise ValueError("Require explicit camera/target coordinates")
    report={"scope":"uncollided scene transmission only; no scattered radiance, thermal emission or polarization claim",
            "snapshot_sha256":sha256(args.snapshot.read_bytes()).hexdigest(),
            "config":config,"material_provenance":provenance,
            "material":[asdict(s) for s in samples],
            "exported_mass_kg":mass(parcels,rhos),"airborne_mass_kg":mass(moving,moving_rhos),
            "mass_audit":"exported inventory only; native mass-history reconciliation required separately",
            "occupied_cells":len(cells),"views":rays}
    with args.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps(rays,indent=2,allow_nan=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot","config","shortwave","longwave","output"):
        p.add_argument("--"+name,type=Path,required=True)
    run(p.parse_args())
