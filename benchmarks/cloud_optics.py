"""Convert an OpenFOAM cloud export into homogeneous bulk Mie coefficients."""
import argparse
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path
import hashlib
import json
from dustphysics.coupling import MaterialSample, UniformGrid, read_foam_cloud, bulk_optics, spatial_optics

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cloud", type=Path, required=True)
    p.add_argument("--material", type=Path, required=True,
                   help="JSON array of wavelength_m, n, k records (relative to host)")
    domain = p.add_mutually_exclusive_group(required=True)
    domain.add_argument("--volume-m3", type=float)
    domain.add_argument("--grid", type=Path, help="JSON UniformGrid: origin_m, spacing_m, shape")
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    material = tuple(MaterialSample(**row) for row in json.loads(a.material.read_text()))
    parcels = read_foam_cloud(a.cloud)
    report = {"cloud_sha256": hashlib.sha256(a.cloud.read_bytes()).hexdigest(),
              "material_sha256": hashlib.sha256(a.material.read_bytes()).hexdigest(),
              "material": [asdict(s) for s in material],
              "parcel_count": len(parcels),
              "miepython": version("miepython"), "vtk": version("vtk"),
              "closure": "independent homogeneous spheres, lossless host, volume average"}
    if a.grid is None:
        report["volume_m3"] = a.volume_m3
        report["coefficients"] = [asdict(row) for row in bulk_optics(parcels,a.volume_m3,material)]
    else:
        grid = UniformGrid(**json.loads(a.grid.read_text()))
        report["grid"] = asdict(grid)
        report["grid_sha256"] = hashlib.sha256(a.grid.read_bytes()).hexdigest()
        report["cells"] = [{"index": cell, "coefficients": [asdict(row) for row in values]}
                           for cell,values in spatial_optics(parcels,grid,material).items()]
    with a.output.open("x") as f:
        json.dump(report, f, indent=2, allow_nan=False)

if __name__ == "__main__":
    main()
