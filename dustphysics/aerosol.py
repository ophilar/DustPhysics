"""Portable aerosol optical properties for climate and particulate applications.

Independent homogeneous spheres, unit-index lossless host, prescribed size
distribution and material samples. No climate or radiative solver is duplicated.
"""
from dataclasses import asdict, dataclass
from importlib.metadata import version
from math import fsum, isfinite, pi
import json
from pathlib import Path
import re

from .scattering import SphereCase, mie_cross_sections, population_cross_sections
from scripts.source_acquisition import read_bounded_file

SCHEMA = "dustphysics.aerosol-optics.v1"
MAX_POPULATION_BINS=4096
MAX_SPECTRAL_NODES=4096
MAX_OPTICS_INPUT_BYTES=16*1024**2


@dataclass(frozen=True)
class SpectralOptics:
    wavelength_m: float
    absorption_m2_kg: float
    scattering_m2_kg: float
    asymmetry: float

    def __post_init__(self):
        if (not all(isfinite(v) for v in (self.wavelength_m, self.absorption_m2_kg,
                                         self.scattering_m2_kg, self.asymmetry))
                or self.wavelength_m <= 0 or min(self.absorption_m2_kg, self.scattering_m2_kg) < 0
                or not -1 <= self.asymmetry <= 1
                or (self.scattering_m2_kg == 0 and self.asymmetry != 0)):
            raise ValueError("Nonphysical aerosol optical properties")


def mass_optics(counts, density_kg_m3, spectrum, *, solve=mie_cross_sections):
    """Size-bin number weights; normalize by total particle mass, not air mass."""
    if not isfinite(density_kg_m3) or density_kg_m3 <= 0:
        raise ValueError("Require positive material density")
    if not counts or len(counts)>MAX_POPULATION_BINS or any(not isfinite(d) or d <= 0 or not isfinite(n) or n < 0
                         for d, n in counts.items()):
        raise ValueError("Require valid diameter population")
    total = fsum(counts.values())
    if not isfinite(total) or total <= 0:
        raise ValueError("Require nonzero particle population")
    weights = tuple((d / 2, n / total) for d, n in counts.items() if n > 0)
    mean_volume = fsum(w * (4 * pi / 3) * r**3 for r, w in weights)
    effective_radius = fsum(w * r**3 for r, w in weights) / fsum(w * r**2 for r, w in weights)
    mass = density_kg_m3 * mean_volume
    if not isfinite(mass) or mass <= 0:
        raise ValueError("Nonrepresentable particle mass")
    from itertools import islice
    samples=tuple(islice(spectrum,MAX_SPECTRAL_NODES+1))
    if not 1<=len(samples)<=MAX_SPECTRAL_NODES or any(a.wavelength_m >= b.wavelength_m for a, b in zip(samples, samples[1:])):
        raise ValueError("Require increasing distinct spectral samples")
    rows = []
    number_weights=dict(weights)
    for sample in samples:
        cross_sections={}
        moments=[]
        for radius,weight in weights:
            cross,g=solve(SphereCase(radius,sample.wavelength_m,sample.n,sample.k))
            cross_sections[radius]=cross
            scattering=cross[2]
            if scattering and (not isfinite(g) or not -1<=g<=1):
                raise ValueError("Invalid native Mie asymmetry")
            moments.append(weight*scattering*g if scattering else 0.)
        _,a,s=population_cross_sections(number_weights,cross_sections)
        moment=fsum(moments)
        rows.append(SpectralOptics(sample.wavelength_m, a / mass, s / mass, moment / s if s else 0.0))
    return tuple(rows), mean_volume, effective_radius


def export_optics(path, *, counts, density_kg_m3, spectrum, material_sha256, material_reference):
    if not re.fullmatch(r"[a-f0-9]{64}", material_sha256) or not material_reference.strip():
        raise ValueError("Require explicit material source fingerprint and reference")
    from itertools import islice
    samples=tuple(islice(spectrum,MAX_SPECTRAL_NODES+1))
    if not 2<=len(samples)<=MAX_SPECTRAL_NODES:
        raise ValueError("Require bounded spectral export with at least two nodes")
    rows, volume, radius = mass_optics(counts, density_kg_m3, samples)
    report = {"schema": SCHEMA, "closure": "independent-homogeneous-spheres-unit-index-host",
              "solver": {"miepython": version("miepython")},
              "material": {"sha256": material_sha256, "reference": material_reference,
                           "density_kg_m3": density_kg_m3},
              "population": [{"diameter_m": d, "number_weight": n} for d, n in sorted(counts.items())],
              "mean_particle_volume_m3": volume, "effective_radius_m": radius,
              "refractive_index_samples": [asdict(s) for s in samples],
              "spectral": [asdict(r) for r in rows]}
    with Path(path).open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return report


def main():
    import argparse
    from .material_data import TabulatedMaterial
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path, required=True)
    parser.add_argument("--density", type=float, required=True, help="Particle material density, kg/m3")
    parser.add_argument("--population", type=Path, required=True, help="JSON list of diameter_m and number_weight")
    parser.add_argument("--wavelengths", type=Path, required=True, help="JSON array of wavelengths in metres")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    material = TabulatedMaterial.from_yaml(args.material)
    population=json.loads(read_bounded_file(args.population,max_bytes=MAX_OPTICS_INPUT_BYTES))
    if not isinstance(population,list) or not 1<=len(population)<=MAX_POPULATION_BINS:
        raise ValueError("Population bin budget exceeded")
    counts = {row["diameter_m"]: row["number_weight"] for row in population}
    if len(counts) != len(population):
        raise ValueError("Duplicate diameter bins")
    wavelengths=json.loads(read_bounded_file(args.wavelengths,max_bytes=MAX_OPTICS_INPUT_BYTES))
    if not isinstance(wavelengths,list) or not 2<=len(wavelengths)<=MAX_SPECTRAL_NODES:
        raise ValueError("Spectral node budget exceeded")
    samples=tuple(material.sample(w) for w in wavelengths)
    export_optics(args.output, counts=counts, density_kg_m3=args.density, spectrum=samples,
                  material_sha256=material.source_sha256, material_reference=material.reference)


if __name__ == "__main__":
    main()
