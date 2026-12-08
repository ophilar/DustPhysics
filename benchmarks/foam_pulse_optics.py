"""Replay one time-dependent native dust cloud at discrete visible/LWIR wavelengths.

This is a scalar independent-sphere coefficient and native volume check, not
a camera render, a polarized transport solver or a validated dust cloud.
The two source spectra have distinct retrieval provenance. No spectral
interpolation across the gap, temporal interpolation, or particle resampling.
"""
import argparse
import hashlib
import json
import re
from dataclasses import asdict
from decimal import Decimal
from importlib.metadata import version
from math import fsum, isclose, isfinite, pi, prod
from pathlib import Path

from benchmarks.foam_mass_history import parse_history
from dustphysics.coupling import (MaterialSample, UniformGrid, bulk_optics,
    cell_parcels, read_foam_cloud_with_density, spatial_optics)
from dustphysics.longwave_data import GRID, read_original_tables
from scripts.source_acquisition import read_bounded_file, sha256_file

TIMES = (.01, .02, .05, .1)
VISIBLE_NM = (470, 520, 660)
LWIR_UM = (8, 10, 12, 14)
SOURCE = "Niger"


def snapshot_paths(base, expected_times):
    """Use the actual converter log, never infer time from VTK file numbering."""
    base = Path(base)
    time = None
    snapshots = {}
    for line in (base/"log.foamToVTK").read_text().splitlines():
        match = re.fullmatch(r"Time:\s+([0-9.eE+-]+)", line.strip())
        if match:
            time = float(match[1])
            continue
        match = re.fullmatch(r'\s*Lagrangian:\s*"([^"]+)"\s*', line)
        if not match:
            continue
        parts = Path(match[1]).parts
        if time is None or time in snapshots or parts[-3:-1] != ("lagrangian","cloud"):
            raise ValueError("Missing time or unexpected native cloud export")
        path = base/"VTK"/"lagrangian"/"cloud"/parts[-1]
        if path.suffix != ".vtk" or not path.is_file():
            raise ValueError("Missing native VTK export")
        snapshots[time] = path
    if set(snapshots) != set(expected_times):
        raise ValueError("Native export times differ from required snapshots")
    actual = set((base/"VTK/lagrangian").rglob("*.vtk"))
    if set(snapshots.values()) != actual or len(set(snapshots.values()))!=len(snapshots):
        raise ValueError("Unmapped or reused native VTK export")
    return dict(sorted(snapshots.items()))


def shortwave_samples(short, wavelengths_nm):
    """Interpolate k only inside measured support; n is the published mean."""
    import numpy as np
    matches=[s for s in short["samples"] if s["name"]==SOURCE]
    if len(matches)!=1:
        raise ValueError("Require unique shortwave source")
    row=matches[0]
    waves=np.asarray(short["wavelengths_nm"],dtype=float)
    requested=np.asarray(wavelengths_nm,dtype=float)
    if (waves.ndim!=1 or len(waves)<2 or not np.all(np.isfinite(waves))
            or np.any(np.diff(waves)<=0) or requested.ndim!=1 or not requested.size
            or not np.all(np.isfinite(requested)) or np.any(np.diff(requested)<=0)
            or requested[0]<waves[0] or requested[-1]>waves[-1]
            or len(row["k"])!=len(waves)
            or not np.all(np.isfinite(row["k"])) or np.any(np.asarray(row["k"])<0)):
        raise ValueError("Invalid or unsupported shortwave grid")
    return [MaterialSample(float(w)*1e-9,row["n_sw"],float(k))
            for w,k in zip(requested,np.interp(requested,waves,row["k"]))]


def spectrum(shortwave, longwave, *, visible_nm=VISIBLE_NM):
    short_raw=read_bounded_file(shortwave,max_bytes=1024**2)
    short=json.loads(short_raw)
    matches=[s for s in short["samples"] if s["name"]==SOURCE]
    if len(matches)!=1:
        raise ValueError("Require unique shortwave source")
    row=matches[0]
    waves=short["wavelengths_nm"]
    if len(waves)!=len(row["k"]) or len(set(waves))!=len(waves):
        raise ValueError("Invalid shortwave source grid")
    if len(row["sigma_k"]) != len(waves) or not all(isfinite(v) and v >= 0 for v in [row["sigma_n_sw"],*row["sigma_k"]]):
        raise ValueError("Invalid reported shortwave uncertainties")
    visible=shortwave_samples(short,visible_nm)
    provenance, tables=read_original_tables(longwave,max_uncompressed_bytes=100000000)
    longrows=[tables[SOURCE][GRID.index(Decimal(w))] for w in LWIR_UM]
    if [row.material.wavelength_m for row in longrows] != [float(Decimal(w)*Decimal('0.000001')) for w in LWIR_UM]:
        raise ValueError("LWIR nodes not on original grid")
    return (*visible,*(r.material for r in longrows)),{
        "source_name":SOURCE,"shortwave":{"doi":short["doi"],"sha256":hashlib.sha256(short_raw).hexdigest(),
            "status":"publisher Table 4 reconciled; spectral mean n",
            "publisher_table_sha256":short["publisher_table_sha256"],"sigma_n_sw":row["sigma_n_sw"],
            "selected_sigma_k":[{"wavelength_m":s.wavelength_m,"sigma_k":row["sigma_k"][waves.index(w)] if w in waves else None} for s,w in zip(visible,visible_nm)],
            "k_interpolation":"piecewise linear within measured wavelength support; interpolated uncertainty not inferred",
            "uncertainty_scope":"reported marginal standard deviations; nominal simulation, no covariance inference"},
        "longwave":{"doi":"10.5194/acp-17-1901-2017","provenance":provenance,
                    "selected_rows":[asdict(r) for r in longrows]},
        "identity_boundary":"same geographical label, not a verified identical aerosol realization"}


def snapshot_optics(parcels, densities, grid, samples, native_mass):
    parcels,densities,samples=tuple(parcels),tuple(densities),tuple(samples)
    if len(parcels)!=len(densities) or any(rho!=2650. for rho in densities):
        raise ValueError("Expected explicit mineral-pulse parcel density")
    mass=fsum(p.multiplicity*pi/6*p.diameter_m**3*rho for p,rho in zip(parcels,densities))
    if not isclose(mass,native_mass,rel_tol=1e-4,abs_tol=5e-12):
        raise ValueError("Exported snapshot disagrees with native suspended mass")
    bins=cell_parcels(parcels,grid)
    cells=spatial_optics(parcels,grid,samples)
    v=grid.cell_volume_m3
    volume=v*prod(grid.shape)
    whole=bulk_optics(parcels,volume,samples)
    keys=("extinction_m_inv","absorption_m_inv","scattering_m_inv")
    integrated=[]
    for i,row in enumerate(whole):
        cross={}
        for key in keys:
            actual=fsum(getattr(rows[i],key)*v for rows in cells.values())
            expected=getattr(row,key)*volume
            if not isclose(actual,expected,rel_tol=1e-12,abs_tol=0):
                raise ArithmeticError("Integrated spatial optics disagree with whole population")
            cross[key.replace("_m_inv","_m2")]=actual
        integrated.append({"wavelength_m":row.wavelength_m,**cross})
    max_phi=max((fsum(p.multiplicity*pi/6*p.diameter_m**3 for p in items)/v
                 for items in bins.values()),default=0.)
    if not 0<=max_phi<=1:
        raise ValueError("Nonphysical audit-grid solid fraction")
    return cells,{"parcel_count":len(parcels),"suspended_mass_kg":mass,"native_mass_kg":native_mass,
                  "occupied_cells":len(bins),"max_cell_solid_fraction":max_phi,
                  "integrated_cross_sections":integrated}


def verify_native_volumes(grid, samples, cells):
    import mitsuba as mi
    from dustphysics.transport import make_volume, mitsuba_volumes
    mi.set_variant("scalar_rgb")
    for sample in samples:
        volume=make_volume(grid,sample.wavelength_m,cells)
        native=mitsuba_volumes(volume)
        for cell,rows in cells.items():
            row=next(r for r in rows if r.wavelength_m==sample.wavelength_m)
            interaction=mi.Interaction3f()
            interaction.p=[a+(i+.5)*h for a,i,h in zip(grid.origin_m,cell,grid.spacing_m)]
            expected={"sigma_t":row.extinction_m_inv,
                      "albedo":row.scattering_m_inv/row.extinction_m_inv if row.extinction_m_inv else 0}
            for key, value in expected.items():
                if not isclose(float(native[key].eval_1(interaction)),value,rel_tol=1e-6,abs_tol=0):
                    raise ArithmeticError("Native optical volume disagrees with cell coefficient")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--artifact",type=Path,required=True)
    p.add_argument("--shortwave",type=Path,required=True)
    p.add_argument("--longwave",type=Path,required=True)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    base=a.artifact/"mineral-pulse-evidence"
    grid=UniformGrid(**json.loads(a.config.read_text())["grid"])
    samples,provenance=spectrum(a.shortwave,a.longwave)
    mass_report=json.loads((a.artifact/"mineral-pulse-mass.json").read_text())
    log=(base/"log.foamRun").read_bytes()
    if not mass_report["passed"] or mass_report["source_sha256"]!=hashlib.sha256(log).hexdigest():
        raise ValueError("Require verified native pulse mass history")
    history={s.time_s:s for s in parse_history(log.decode(),allow_inlet_escape=True)}
    snapshots=[]
    for time,path in snapshot_paths(base,TIMES).items():
        parcels,rhos=read_foam_cloud_with_density(path)
        cells,summary=snapshot_optics(parcels,rhos,grid,samples,history[time].suspended_kg)
        verify_native_volumes(grid,samples,cells)
        snapshots.append({"time_s":time,"cloud_sha256":sha256_file(path),
                          **summary,"cells":[{"index":idx,"coefficients":[asdict(r) for r in rows]}
                                              for idx,rows in cells.items()]})
    report={"scope":"native prescribed mineral pulse; independent scalar coefficients at discrete wavelengths",
            "grid":asdict(grid),"material":[asdict(s) for s in samples],"material_provenance":provenance,
            "openfoam_revision":(base/"openfoam-commit.txt").read_text().strip(),
            "thirdparty_revision":(base/"thirdparty-commit.txt").read_text().strip(),
            "mass_history_sha256":mass_report["source_sha256"],
            "packages":{name:version(name) for name in ("miepython","vtk","mitsuba","numpy")},
            "native_volume_queries_verified":True,"snapshots":snapshots}
    with a.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps([{k:v for k,v in s.items() if k!="cells"} for s in snapshots],indent=2))


if __name__=="__main__":
    main()
