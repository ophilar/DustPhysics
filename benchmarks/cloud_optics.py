"""Convert an OpenFOAM cloud export into homogeneous bulk Mie coefficients."""
import argparse
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path
import hashlib
import json
from dustphysics.coupling import MaterialSample, read_foam_cloud, bulk_optics

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cloud", type=Path, required=True)
    p.add_argument("--material", type=Path, required=True,
                   help="JSON array of wavelength_m, n, k records (relative to host)")
    p.add_argument("--volume-m3", type=float, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    material = tuple(MaterialSample(**row) for row in json.loads(a.material.read_text()))
    parcels = read_foam_cloud(a.cloud)
    result = bulk_optics(parcels, a.volume_m3, material)
    report = {"cloud_sha256": hashlib.sha256(a.cloud.read_bytes()).hexdigest(),
              "material_sha256": hashlib.sha256(a.material.read_bytes()).hexdigest(),
              "material": [asdict(s) for s in material],
              "volume_m3": a.volume_m3, "parcel_count": len(parcels),
              "miepython": version("miepython"), "vtk": version("vtk"),
              "closure": "independent homogeneous spheres, lossless host, volume average",
              "coefficients": [asdict(row) for row in result]}
    with a.output.open("x") as f:
        json.dump(report, f, indent=2, allow_nan=False)

if __name__ == "__main__":
    main()
