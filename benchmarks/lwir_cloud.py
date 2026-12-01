"""Measured-input LWIR spectral screening, not a calibrated cloud simulation."""
import argparse
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path
from time import perf_counter
import json

from dustphysics.longwave_data import read_original_tables
from dustphysics.cloud_scale import number_densities_from_mass_fractions, cloud_moments, homogeneous_optics


def run(source, output):
    start = perf_counter()
    provenance, tables = read_original_tables(source, max_uncompressed_bytes=100000000)
    # Explicit illustrative population and path, not chamber measurements.
    density, concentration, volume, path = 2650., 1e-3, 1e6, 100.
    fractions = {1e-6: .25, 5e-6: .25, 10e-6: .25, 20e-6: .25}
    counts = number_densities_from_mass_fractions(concentration, density, fractions)
    result = []
    for name, rows in tables.items():
        # Published exact grid: 8.00 through 14.00 µm, inclusive.
        selected = rows[250:551]
        optics = homogeneous_optics(counts, [row.material for row in selected], path)
        result.append({"source": name,
                       "published_rows": [asdict(row) for row in rows],
                       "lwir_optics": optics})
    report = {"scope": "retrieved natural-dust effective indices; synthetic size, concentration and path; independent spheres; direct transmission only",
              "doi": "10.5194/acp-17-1901-2017", "provenance": provenance,
              "packages": {"miepython": version("miepython")},
              "population": {"mass_fractions": fractions, "density_kg_m3": density,
                             "moments": asdict(cloud_moments(counts, density, volume)), "path_m": path},
              "results": result, "elapsed_seconds": perf_counter()-start}
    with Path(output).open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
    print(json.dumps({"source_tables": len(result), "rows_per_table": len(tables[next(iter(tables))]),
                      "lwir_samples_per_table": len(result[0]["lwir_optics"]),
                      "mie_cases": len(result)*len(result[0]["lwir_optics"])*len(counts),
                      "min_direct_transmission": min(v["direct_transmittance"] for row in result for v in row["lwir_optics"]),
                      "max_direct_transmission": max(v["direct_transmittance"] for row in result for v in row["lwir_optics"]),
                      "elapsed_seconds": report["elapsed_seconds"]}))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    run(args.source, args.output)
