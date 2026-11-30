"""Couple representative parcels to independent-sphere optical coefficients.

No CFD, electromagnetic solver, or radiative-transfer solver is reimplemented.
The closure assumes homogeneous spheres of one supplied material, a lossless
host, and independent scattering. Spatial averaging loses correlations.
"""
from dataclasses import dataclass
from math import fsum, isfinite, pi
from pathlib import Path
from .scattering import SphereCase, mie_sphere

@dataclass(frozen=True)
class Parcel:
    position_m: tuple[float, float, float]
    velocity_m_s: tuple[float, float, float]
    diameter_m: float
    multiplicity: float

    def __post_init__(self):
        if len(self.position_m) != 3 or len(self.velocity_m_s) != 3:
            raise ValueError("Expected three-dimensional position and velocity")
        if not all(isfinite(v) for v in (*self.position_m, *self.velocity_m_s, self.diameter_m, self.multiplicity)):
            raise ValueError("Nonfinite parcel field")
        if self.diameter_m <= 0 or self.multiplicity < 0:
            raise ValueError("Diameter must be positive and multiplicity nonnegative")

def read_foam_cloud(path):
    """Read legacy OpenFOAM foamToVTK POLYDATA using the upstream VTK reader.

    Requires point fields d, nParticle and U from MomentumParcel; no guessed
    particle weights. OpenFOAM's legacy exporter stores float32 fields.
    """
    from vtkmodules.vtkIOLegacy import vtkPolyDataReader
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(path)
    reader = vtkPolyDataReader()
    reader.SetFileName(str(path))
    reader.ReadAllFieldsOn()
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    if not reader.IsFilePolyData():
        raise ValueError("Expected legacy VTK POLYDATA")
    reader.Update()
    if reader.GetErrorCode():
        raise ValueError(f"VTK reader error {reader.GetErrorCode()}")
    cloud = reader.GetOutput()
    count = cloud.GetNumberOfPoints()
    data = cloud.GetPointData()
    fields = {}
    for name, components in (("d", 1), ("nParticle", 1), ("U", 3)):
        field = data.GetArray(name)
        if field is None or field.GetNumberOfComponents() != components or field.GetNumberOfTuples() != count:
            raise ValueError(f"Missing or malformed parcel field: {name}")
        fields[name] = field
    return tuple(Parcel(tuple(cloud.GetPoint(i)), tuple(fields["U"].GetTuple(i)),
                        fields["d"].GetTuple1(i), fields["nParticle"].GetTuple1(i))
                 for i in range(count))

@dataclass(frozen=True)
class MaterialSample:
    wavelength_m: float
    n: float
    k: float

    def __post_init__(self):
        # Same spectral convention and domain as the existing Mie adapter.
        SphereCase(1.0, self.wavelength_m, self.n, self.k)

@dataclass(frozen=True)
class BulkOptics:
    wavelength_m: float
    extinction_m_inv: float
    absorption_m_inv: float
    scattering_m_inv: float

def bulk_optics(parcels, volume_m3, spectrum):
    """Number-weighted cross sections per supplied representative volume.

    The caller must establish that the exported cloud belongs to this volume
    and justify independent scattering. This does not infer local density,
    spatial correlations, emission, phase matrices or coherent propagation.
    No interpolation/extrapolation of material constants.
    """
    if not isfinite(volume_m3) or volume_m3 <= 0:
        raise ValueError("Representative volume must be finite and positive")
    spectrum = tuple(spectrum)
    if not spectrum or len({s.wavelength_m for s in spectrum}) != len(spectrum):
        raise ValueError("Provide distinct, explicit spectral samples")
    weights = {}
    for p in parcels:
        if p.multiplicity:
            weights.setdefault(p.diameter_m, []).append(p.multiplicity)
    counts = {d: fsum(values) for d, values in weights.items()}
    result = []
    for sample in spectrum:
        terms = []
        for diameter, number in counts.items():
            radius = diameter/2
            eff = mie_sphere(SphereCase(radius, sample.wavelength_m, sample.n, sample.k))
            area_density = number*pi*radius**2/volume_m3
            terms.append((area_density*eff.extinction, area_density*eff.absorption,
                          area_density*eff.scattering))
        coefficients = tuple(fsum(t[i] for t in terms) for i in range(3))
        if not all(isfinite(v) for v in coefficients):
            raise ValueError("Nonfinite optical coefficient")
        result.append(BulkOptics(sample.wavelength_m, *coefficients))
    return tuple(result)
