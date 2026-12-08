"""Couple representative parcels to independent-sphere optical coefficients.

No CFD, electromagnetic solver, or radiative-transfer solver is reimplemented.
The closure assumes homogeneous spheres of one supplied material, a lossless
host, and independent scattering. Spatial averaging loses correlations.
"""
from dataclasses import dataclass
from functools import cache
from math import fsum, isfinite, pi
from pathlib import Path
from .scattering import SphereCase, mie_sphere

MAX_PHASE_PARCELS = 1_000_000
MAX_VTK_BYTES = 512*1024**2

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

def _read_foam_fields(path, specs):
    """Read explicit point fields through the upstream VTK reader."""
    from vtkmodules.vtkIOLegacy import vtkPolyDataReader
    path = Path(path)
    if not path.is_file() or path.is_symlink():
        raise ValueError("Expected ordinary native VTK input")
    if path.stat().st_size>MAX_VTK_BYTES:
        raise ValueError("Native VTK input exceeds byte budget")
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
    if count>MAX_PHASE_PARCELS:
        raise ValueError("Native VTK parcel budget exceeded")
    data = cloud.GetPointData()
    fields = {}
    for name, components in specs:
        field = data.GetArray(name)
        if field is None or field.GetNumberOfComponents() != components or field.GetNumberOfTuples() != count:
            raise ValueError(f"Missing or malformed parcel field: {name}")
        fields[name] = field
    return cloud, fields

def _parcels_from_fields(cloud, fields):
    return tuple(Parcel(tuple(cloud.GetPoint(i)), tuple(fields["U"].GetTuple(i)),
                        fields["d"].GetTuple1(i), fields["nParticle"].GetTuple1(i))
                 for i in range(cloud.GetNumberOfPoints()))

_PARCEL_FIELDS = (("d", 1), ("nParticle", 1), ("U", 3))

def read_foam_cloud(path):
    """Read legacy OpenFOAM parcels; require explicit diameter, multiplicity and velocity."""
    return _parcels_from_fields(*_read_foam_fields(path, _PARCEL_FIELDS))

def read_foam_inventory(path, *, require_active=True):
    """Load density and optional active flags once from the native point data."""
    specs=(*_PARCEL_FIELDS,("rho",1))
    if require_active:
        specs+=(("active",1),)
    cloud,fields=_read_foam_fields(path,specs)
    count=cloud.GetNumberOfPoints()
    densities=tuple(fields["rho"].GetTuple1(i) for i in range(count))
    if not all(isfinite(rho) and rho>0 for rho in densities):
        raise ValueError("Invalid parcel density")
    parcels=_parcels_from_fields(cloud,fields)
    flags=None
    if require_active:
        flags=tuple(fields["active"].GetTuple1(i) for i in range(count))
        if any(flag not in (0,1) for flag in flags):
            raise ValueError("Invalid native active flag")
    return parcels,densities,flags


def read_foam_cloud_with_density(path, *, moving_only=False):
    """Read aligned density; optionally require native active flags for airborne optics."""
    parcels,densities,flags=read_foam_inventory(path,require_active=moving_only)
    if moving_only:
        selected=tuple(i for i,flag in enumerate(flags) if flag==1)
        return tuple(parcels[i] for i in selected),tuple(densities[i] for i in selected)
    return parcels,densities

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

def diameter_counts(parcels):
    weights = {}
    for p in parcels:
        if p.multiplicity:
            weights.setdefault(p.diameter_m, []).append(p.multiplicity)
    return {d: fsum(values) for d, values in weights.items()}

def bulk_optics(parcels, volume_m3, spectrum):
    """Number-weighted cross sections per supplied representative volume.

    The caller must establish that the exported cloud belongs to this volume
    and justify independent scattering. This does not infer local density,
    spatial correlations, emission, phase matrices or coherent propagation.
    No interpolation/extrapolation of material constants.
    """
    return _bulk_optics(parcels, volume_m3, spectrum, mie_sphere)

def _bulk_optics(parcels, volume_m3, spectrum, solve):
    return _bulk_from_counts(diameter_counts(parcels),volume_m3,spectrum,solve)

def bulk_optics_from_counts(counts,volume_m3,spectrum):
    """Exact diameter populations with real-valued statistical multiplicities.

    No particle positions are constructed. Same independent-sphere closure
    used by the parcel adapter; fractional counts are population expectations.
    """
    return _bulk_from_counts(counts,volume_m3,spectrum,mie_sphere)

def _bulk_from_counts(counts,volume_m3,spectrum,solve):
    if not isfinite(volume_m3) or volume_m3 <= 0:
        raise ValueError("Representative volume must be finite and positive")
    spectrum = tuple(spectrum)
    if not spectrum or len({s.wavelength_m for s in spectrum}) != len(spectrum):
        raise ValueError("Provide distinct, explicit spectral samples")
    if any(not isfinite(d) or d<=0 or not isfinite(n) or n<0 for d,n in counts.items()):
        raise ValueError("Invalid diameter population")
    result = []
    for sample in spectrum:
        terms = []
        for diameter, number in counts.items():
            if number==0:
                continue
            radius = diameter/2
            eff = solve(SphereCase(radius, sample.wavelength_m, sample.n, sample.k))
            area_density = number*pi*radius**2/volume_m3
            terms.append((area_density*eff.extinction, area_density*eff.absorption,
                          area_density*eff.scattering))
        coefficients = tuple(fsum(t[i] for t in terms) for i in range(3))
        if not all(isfinite(v) for v in coefficients):
            raise ValueError("Nonfinite optical coefficient")
        result.append(BulkOptics(sample.wavelength_m, *coefficients))
    return tuple(result)

@dataclass(frozen=True)
class UniformGrid:
    """Cartesian grid of half-open cells; all coordinates and lengths in SI."""
    origin_m: tuple[float, float, float]
    spacing_m: tuple[float, float, float]
    shape: tuple[int, int, int]

    def __post_init__(self):
        if len(self.origin_m) != 3 or len(self.spacing_m) != 3 or len(self.shape) != 3:
            raise ValueError("Grid must be three-dimensional")
        if not all(isfinite(v) for v in self.origin_m) or not all(isfinite(v) and v > 0 for v in self.spacing_m):
            raise ValueError("Grid origin and positive spacing must be finite")
        if not all(type(v) is int and v > 0 for v in self.shape):
            raise ValueError("Grid shape must contain positive integers")
        if not all(isfinite(a+n*h) and a+n*h > a for a,h,n in zip(self.origin_m,self.spacing_m,self.shape)):
            raise ValueError("Grid bounds must be representable")
        if not isfinite(self.cell_volume_m3) or self.cell_volume_m3 <= 0:
            raise ValueError("Cell volume must be representable and positive")

    @property
    def cell_volume_m3(self):
        from math import prod
        return prod(self.spacing_m)

    def cell(self, position):
        from math import floor
        indexes = []
        for x,a,h,n in zip(position,self.origin_m,self.spacing_m,self.shape):
            if not a <= x < a+n*h:
                raise ValueError(f"Parcel outside grid: {position}")
            i = floor((x-a)/h)
            if not 0 <= i < n:
                raise ValueError(f"Parcel grid index not representable: {position}")
            indexes.append(i)
        return tuple(indexes)

class ParcelBins:
    """One validated cell assignment for a specific snapshot and grid."""
    def __init__(self,parcels,grid,*,max_parcels=MAX_PHASE_PARCELS):
        if type(max_parcels) is not int or max_parcels<1:
            raise ValueError("Require positive parcel budget")
        self.grid=grid
        self.count=0
        cells={}
        for parcel in parcels:
            self.count+=1
            if self.count>max_parcels:
                raise ValueError("Phase parcel budget exceeded")
            cell=grid.cell(parcel.position_m)
            if parcel.multiplicity:
                cells.setdefault(cell,[]).append(parcel)
        self.cells=dict(sorted(cells.items()))


def cell_parcels(parcels, grid, *, max_parcels=MAX_PHASE_PARCELS):
    """Reuse a validated assignment, or group a raw parcel iterable once."""
    if isinstance(parcels,ParcelBins):
        if parcels.grid!=grid:
            raise ValueError("Parcel assignment belongs to a different grid")
        if parcels.count>max_parcels:
            raise ValueError("Phase parcel budget exceeded")
        return parcels.cells
    return ParcelBins(parcels,grid,max_parcels=max_parcels).cells


def parcel_sampling_summary(bins, grid):
    """Describe the existing cell assignment without altering the density field.

    Solid volume weights describe numerical sampling of material volume,
    not optical cross section or an inferred microscopic correlation length.
    """
    from math import prod
    counts = [len(items) for items in bins.values()]
    volumes = [fsum(p.multiplicity*pi/6*p.diameter_m**3 for p in items)
               for items in bins.values()]
    total = fsum(volumes)
    singleton = sum(n == 1 for n in counts)
    return {"grid_cells":prod(grid.shape), "occupied_cells":len(counts),
            "nonzero_parcels":sum(counts), "singleton_cells":singleton,
            "occupied_fraction":len(counts)/prod(grid.shape),
            "mean_parcels_per_occupied_cell":sum(counts)/len(counts) if counts else None,
            "represented_solid_volume_m3":total,
            "solid_volume_fraction_in_singleton_cells":
                fsum(v for n,v in zip(counts,volumes) if n==1)/total if total>0 else None}


def spatial_optics(parcels, grid, spectrum):
    """Sparse map of occupied cell -> optical coefficients using existing closure.

    Absent cells represent exactly zero particles within the supplied snapshot,
    not unknown material or unresolved space. All supplied parcels must fit.
    Parcel locations are assigned to one cell, not interpreted as microscopic
    positions for coherent propagation.
    """
    spectrum = tuple(spectrum)
    # Validate even for an empty cloud using the same authoritative closure.
    bulk_optics((), grid.cell_volume_m3, spectrum)
    bins = cell_parcels(parcels, grid)
    # Exact parameter keys only; one run owns the cache, without quantization.
    solve = cache(mie_sphere)
    return {cell: _bulk_optics(items, grid.cell_volume_m3, spectrum, solve)
            for cell,items in sorted(bins.items())}
