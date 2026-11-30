"""Replay a completed upstream OpenFOAM artifact without rebuilding the solver."""
import argparse
from dataclasses import asdict
from importlib.metadata import version
from math import fsum, pi, isclose
from pathlib import Path
from time import perf_counter
import hashlib
import json
import re

from dustphysics.coupling import (UniformGrid, MaterialSample, read_foam_cloud_with_density,
    spatial_optics, cell_parcels, bulk_optics, diameter_counts)
from dustphysics.transport import make_volume, mitsuba_volumes

def final_log_state(text):
    counts = re.findall(r"Current number of parcels\s*=\s*(\d+)",text)
    masses = re.findall(r"Current mass in system\s*=\s*([0-9.eE+-]+)",text)
    if not counts or not masses or len(counts)!=len(masses):
        raise ValueError("Missing or inconsistent native parcel/mass log")
    return int(counts[-1]),float(masses[-1])

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifact",type=Path,required=True)
    parser.add_argument("--config",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    grid = UniformGrid(**config["grid"])
    sample = MaterialSample(**config["material"])
    base = args.artifact/"openfoam-evidence"
    paths = list((base/"VTK/lagrangian").rglob("*.vtk"))
    if len(paths)!=1:
        raise ValueError("Expected one native parcel snapshot")
    cloud = paths[0]
    native_count,native_mass = final_log_state((base/"log.foamRun").read_text())
    parcels,densities = read_foam_cloud_with_density(cloud)
    mass = fsum(p.multiplicity*pi/6*p.diameter_m**3*rho for p,rho in zip(parcels,densities))
    if len(parcels)!=native_count or not isclose(mass,native_mass,rel_tol=config["mass_rtol"],abs_tol=0):
        raise ValueError(f"Native parcel/mass mismatch: {len(parcels)}, {mass}, expected {native_count}, {native_mass}")
    bins = cell_parcels(parcels,grid)
    start = perf_counter()
    baseline = {cell:bulk_optics(items,grid.cell_volume_m3,[sample]) for cell,items in bins.items()}
    baseline_s = perf_counter()-start
    start = perf_counter()
    optimized = spatial_optics(parcels,grid,[sample])
    cached_s = perf_counter()-start
    if baseline!=optimized:
        raise ValueError("Exact-key cache changed coefficients")
    volume = make_volume(grid,sample.wavelength_m,optimized)
    import mitsuba as mi
    mi.set_variant("scalar_rgb")
    native = mitsuba_volumes(volume)
    for cell,rows in optimized.items():
        row, = rows
        interaction = mi.Interaction3f()
        interaction.p = [a+(i+.5)*h for a,i,h in zip(grid.origin_m,cell,grid.spacing_m)]
        e = float(native["sigma_t"].eval_1(interaction))
        if not isclose(e,row.extinction_m_inv,rel_tol=1e-6,abs_tol=0):
            raise ValueError(f"Native extinction mismatch at {cell}")
    counts = diameter_counts(parcels)
    report = {
        "scope":"synthetic optical material on real upstream transport snapshot; not validated dust",
        "cloud_sha256":hashlib.sha256(cloud.read_bytes()).hexdigest(),
        "openfoam_revision":(base/"openfoam-commit.txt").read_text().strip(),
        "thirdparty_revision":(base/"thirdparty-commit.txt").read_text().strip(),
        "config":config,"packages":{p:version(p) for p in ("vtk","miepython","mitsuba","numpy")},
        "parcel_count":len(parcels),"distinct_diameters":len(counts),"occupied_cells":len(bins),
        "native_mass_kg":native_mass,"export_mass_kg":mass,
        "max_cell_solid_fraction":max((fsum(p.multiplicity*pi/6*p.diameter_m**3 for p in items)/grid.cell_volume_m3 for items in bins.values()),default=0),
        "uncached_cellwise_seconds":baseline_s,"cached_seconds":cached_s,
        "uncached_solver_calls":sum(len(diameter_counts(items)) for items in bins.values()),
        "cached_solver_calls":len(counts),"exact_coefficient_agreement":True,
        "native_volume_queries_verified":True,
        "cells":[{"index":cell,"coefficients":[asdict(row) for row in rows]} for cell,rows in optimized.items()]
    }
    if "phase" in config:
        from dustphysics.spatial_phase import compressed_spatial_phase_medium
        start = perf_counter()
        model = compressed_spatial_phase_medium(parcels,grid,sample,**config["phase"])
        phase = mi.load_dict(model.phase)
        from dustphysics.transport import medium
        native_medium = medium(model.volume,model.phase)
        import numpy as np
        if not np.allclose(model.volume.extinction,volume.extinction,rtol=1e-6,atol=0):
            raise ValueError("Compressed phase model changed extinction")
        if not np.allclose(model.volume.albedo,volume.albedo,rtol=1e-6,atol=0):
            raise ValueError("Compressed phase model changed albedo")
        # Native phase normalization and finite positivity at every scattering cell.
        # Integrate sampled PDF; angular refinement also enforced upstream per sphere.
        from math import sqrt
        mu = np.linspace(-1,1,257)
        errors = []
        for cell in bins:
            if not model.volume.albedo[tuple(reversed(cell))+(0,)]:
                continue
            interaction = mi.MediumInteraction3f()
            interaction.p = [a+(i+.5)*h for a,i,h in zip(grid.origin_m,cell,grid.spacing_m)]
            interaction.wi = [0,0,-1]
            values = np.array([float(phase.eval_pdf(mi.PhaseFunctionContext(),interaction,
                            [sqrt(max(0,1-x*x)),0,x])[1]) for x in mu])
            if not np.all(np.isfinite(values)) or np.any(values<0):
                raise ValueError("Invalid native compressed PDF")
            errors.append(abs(float(2*pi*np.trapezoid(values,mu))-1))
        worst = max(errors,default=0)
        if worst>config["phase"]["tolerance"]:
            raise ValueError(f"Native phase normalization error {worst}")
        report["phase_compression"] = {"exact_size_components":len(counts),
            "cell_components":model.component_count,
            "dense_weight_bytes":model.weight_bytes,
            "exact_size_dense_weight_bytes":max(0,len(counts)-1)*4*int(np.prod(grid.shape)),
            "native_normalization_error":worst,"construction_and_validation_seconds":perf_counter()-start}
    with args.output.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in report.items() if k!="cells"},indent=2))

if __name__=="__main__":
    main()
