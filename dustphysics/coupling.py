"""Couple representative parcels to independent-sphere optical coefficients.

No CFD, electromagnetic solver, or radiative-transfer solver is reimplemented.
The closure assumes homogeneous spheres of one supplied material, a lossless
host, and independent scattering. Spatial averaging loses correlations.
"""
from dataclasses import dataclass
from functools import cache, cached_property
from math import fsum, isfinite, pi
from scripts.source_acquisition import checked_input_file
from .scattering import SphereCase, mie_sphere, sphere_cross_sections, population_cross_sections

MAX_PHASE_PARCELS = 1_000_000
MAX_VTK_BYTES = 512*1024**2

@dataclass(frozen=True)
class Parcel:
    position_m: tuple[float, float, float]
    velocity_m_s: tuple[float, float, float]
    diameter_m: float
    multiplicity: float
    temperature_k: float | None = None

    def __post_init__(self):
        if len(self.position_m) != 3 or len(self.velocity_m_s) != 3:
            raise ValueError("Expected three-dimensional position and velocity")
        if not all(isfinite(v) for v in (*self.position_m, *self.velocity_m_s, self.diameter_m, self.multiplicity)):
            raise ValueError("Nonfinite parcel field")
        if self.diameter_m <= 0 or self.multiplicity < 0:
            raise ValueError("Diameter must be positive and multiplicity nonnegative")
        if self.temperature_k is not None and (not isfinite(self.temperature_k) or self.temperature_k<=0):
            raise ValueError("Require positive finite native parcel temperature")

def preflight_foam_ascii(path):
    """Bound native legacy POLYDATA declarations before invoking VTK.

    The OpenFOAM export contract uses ASCII point coordinates, optional
    vertex connectivity and point FIELD arrays, not arbitrary VTK datasets.
    """
    path=checked_input_file(path,max_bytes=MAX_VTK_BYTES)
    with path.open("rb") as stream:
        def line():
            value=stream.readline(1024**2+1)
            if len(value)>1024**2:
                raise ValueError("Native VTK line budget exceeded")
            return value
        if not line().startswith(b"# vtk DataFile Version"):
            raise ValueError("Expected native legacy VTK header")
        line()
        if line().strip()!=b"ASCII" or line().split()!=[b"DATASET",b"POLYDATA"]:
            raise ValueError("Require native ASCII VTK POLYDATA")
        def tokens():
            while value:=line():
                yield from value.split()
        values=iter(tokens())
        def take():
            try:
                return next(values)
            except StopIteration as exc:
                raise ValueError("Truncated native VTK declaration") from exc
        def expect(token):
            if take()!=token:
                raise ValueError("Unexpected native VTK declaration")
        def integer():
            token=take()
            if not token.isdigit() or len(token)>12:
                raise ValueError("Invalid native VTK count")
            return int(token)
        def numbers(count):
            for _ in range(count):
                try:
                    float(take())
                except ValueError as exc:
                    raise ValueError("Invalid native VTK numeric payload") from exc
        expect(b"POINTS")
        points=integer()
        if points>MAX_PHASE_PARCELS:
            raise ValueError("Native VTK parcel budget exceeded")
        if take() not in (b"float",b"double"):
            raise ValueError("Invalid native VTK coordinate type")
        numbers(3*points)
        section=take()
        if section==b"VERTICES":
            vertices,entries=integer(),integer()
            if vertices!=points or entries!=2*points:
                raise ValueError("Invalid native VTK vertex budget")
            for _ in range(vertices):
                if integer()!=1 or integer()>=points:
                    raise ValueError("Invalid native VTK vertex connectivity")
            section=take()
        if section!=b"POINT_DATA" or integer()!=points:
            raise ValueError("Invalid native VTK point-data count")
        expect(b"FIELD")
        take()  # native field collection name
        fields=integer()
        if not 1<=fields<=16:
            raise ValueError("Native VTK field budget exceeded")
        names=set()
        for _ in range(fields):
            name=take()
            components,count=integer(),integer()
            dtype=take()
            if (name in names or not 1<=components<=3 or count!=points
                    or dtype not in (b"float",b"double",b"int",b"unsigned_int",b"long",b"long_long",b"char",b"unsigned_char",b"short",b"unsigned_short")):
                raise ValueError("Invalid native VTK field declaration")
            names.add(name)
            numbers(components*count)
        if next(values,None) is not None:
            raise ValueError("Unexpected trailing native VTK section")
    return path,points


def _read_foam_fields(path, specs):
    """Read explicit point fields through the upstream VTK reader."""
    from vtkmodules.vtkIOLegacy import vtkPolyDataReader
    path,expected_count=preflight_foam_ascii(path)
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
    if count!=expected_count:
        raise ValueError("Native VTK point count differs from preflight")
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
                        fields["d"].GetTuple1(i), fields["nParticle"].GetTuple1(i),
                        fields["T"].GetTuple1(i) if "T" in fields else None)
                 for i in range(cloud.GetNumberOfPoints()))

_PARCEL_FIELDS = (("d", 1), ("nParticle", 1), ("U", 3))

def read_foam_cloud(path):
    """Read legacy OpenFOAM parcels; require explicit diameter, multiplicity and velocity."""
    return _parcels_from_fields(*_read_foam_fields(path, _PARCEL_FIELDS))

def read_foam_inventory(path, *, require_active=True, require_temperature=False):
    """Load density and optional active flags once from the native point data."""
    specs=(*_PARCEL_FIELDS,("rho",1))
    if require_temperature:
        specs+=(("T",1),)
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
    counts = diameter_counts(parcels)
    return _bulk_from_counts(counts,volume_m3,validated_optical_spectrum(volume_m3,spectrum),solve)

def bulk_optics_from_counts(counts,volume_m3,spectrum):
    """Exact diameter populations with real-valued statistical multiplicities.

    No particle positions are constructed. Same independent-sphere closure
    used by the parcel adapter; fractional counts are population expectations.
    """
    return _bulk_from_counts(counts,volume_m3,validated_optical_spectrum(volume_m3,spectrum),mie_sphere)

def validated_optical_spectrum(volume_m3,spectrum):
    if not isfinite(volume_m3) or volume_m3 <= 0:
        raise ValueError("Representative volume must be finite and positive")
    spectrum = tuple(spectrum)
    if not spectrum or len({s.wavelength_m for s in spectrum}) != len(spectrum):
        raise ValueError("Provide distinct, explicit spectral samples")
    return spectrum


def _cross_section_lookup(solve):
    """Scope exact cross sections to one spectrum/population operation.

    Cache the area conversion as well as the upstream solve: repeated cells
    with identical sizes need neither a new SphereCase nor a conversion.
    """
    @cache
    def cross_section(diameter,sample):
        case=SphereCase(diameter/2,sample.wavelength_m,sample.n,sample.k)
        return sphere_cross_sections(case,solve(case))
    return cross_section


def _bulk_from_counts(counts,volume_m3,spectrum,solve,*,cross_section=None):
    if any(not isfinite(d) or d<=0 or not isfinite(n) or n<0 for d,n in counts.items()):
        raise ValueError("Invalid diameter population")
    if cross_section is None:
        cross_section=_cross_section_lookup(solve)
    result = []
    for sample in spectrum:
        cross={}
        for diameter,number in counts.items():
            if number:
                cross[diameter]=cross_section(diameter,sample)
        coefficients=tuple(v/volume_m3 for v in population_cross_sections(counts,cross))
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

    def axis_index(self,axis,x):
        """Shared half-open cell predicate for finite represented coordinates."""
        from math import floor, inf, nextafter
        from fractions import Fraction
        a,h,n=self.origin_m[axis],self.spacing_m[axis],self.shape[axis]
        if not isfinite(x):
            raise ValueError("Require finite grid coordinate")
        # Outward-rounded enclosure of the normalized coordinate. Only
        # ambiguous floor decisions pay for the exact dyadic predicate.
        d=x-a
        lo=nextafter(nextafter(d,-inf)/h,-inf)
        hi=nextafter(nextafter(d,inf)/h,inf)
        if isfinite(lo) and isfinite(hi) and floor(lo)==floor(hi):
            i=floor(lo)
        else:
            i=(Fraction(x)-Fraction(a))//Fraction(h)
        if not 0<=i<n:
            raise ValueError(f"Coordinate outside grid: axis {axis}, {x}")
        return i

    def cell(self, position):
        if len(position)!=3:
            raise ValueError("Require three-dimensional parcel position")
        return tuple(self.axis_index(axis,x) for axis,x in enumerate(position))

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

    @cached_property
    def diameter_counts(self):
        """One exact, wavelength-independent aggregation per occupied grid."""
        return {cell:diameter_counts(items) for cell,items in self.cells.items()}


def cell_parcels(parcels, grid, *, max_parcels=MAX_PHASE_PARCELS):
    """Reuse a validated assignment, or group a raw parcel iterable once."""
    if isinstance(parcels,ParcelBins):
        if parcels.grid!=grid:
            raise ValueError("Parcel assignment belongs to a different grid")
        if parcels.count>max_parcels:
            raise ValueError("Phase parcel budget exceeded")
        return parcels.cells
    return ParcelBins(parcels,grid,max_parcels=max_parcels).cells


def cell_diameter_counts(parcels,grid,*,max_parcels=MAX_PHASE_PARCELS):
    if isinstance(parcels,ParcelBins):
        cell_parcels(parcels,grid,max_parcels=max_parcels)
        return parcels.diameter_counts
    return ParcelBins(parcels,grid,max_parcels=max_parcels).diameter_counts


def _parcel_solid_volume(p):
    return p.multiplicity*pi/6*p.diameter_m**3


def cell_solid_volumes(bins):
    """Represented solid material volume per existing occupied cell, in m³."""
    return {cell:fsum(_parcel_solid_volume(p) for p in items)
            for cell,items in bins.items()}


def parcel_sampling_summary(bins, grid):
    """Describe the existing cell assignment without altering the density field.

    Solid volume weights describe numerical sampling of material volume,
    not optical cross section or an inferred microscopic correlation length.
    """
    from math import prod
    from statistics import median
    counts = []
    volumes = []
    effective = []
    for items in bins.values():
        weights=[_parcel_solid_volume(p) for p in items]
        counts.append(len(weights))
        volumes.append(fsum(weights))
        peak=max(weights,default=0.)
        if peak>0:
            scaled=[w/peak for w in weights]
            effective.append(fsum(scaled)**2/fsum(w*w for w in scaled))
        else:
            effective.append(0.)
    total = fsum(volumes)
    singleton = sum(n == 1 for n in counts)
    return {"grid_cells":prod(grid.shape), "occupied_cells":len(counts),
            "nonzero_parcels":sum(counts), "singleton_cells":singleton,
            "occupied_fraction":len(counts)/prod(grid.shape),
            "mean_parcels_per_occupied_cell":sum(counts)/len(counts) if counts else None,
            "median_solid_volume_effective_parcels":median(effective) if effective else None,
            "solid_volume_weighted_effective_parcels":
                fsum((v/total)*n for v,n in zip(volumes,effective)) if total>0 else None,
            "represented_solid_volume_m3":total,
            "max_cell_solid_fraction":max(volumes,default=0.)/grid.cell_volume_m3,
            "solid_volume_fraction_in_singleton_cells":
                fsum(v for n,v in zip(counts,volumes) if n==1)/total if total>0 else None}


def spatial_optics(parcels, grid, spectrum, *, solve=None):
    """Sparse map of occupied cell -> optical coefficients using existing closure.

    Absent cells represent exactly zero particles within the supplied snapshot,
    not unknown material or unresolved space. All supplied parcels must fit.
    Parcel locations are assigned to one cell, not interpreted as microscopic
    positions for coherent propagation.
    """
    volume_m3 = grid.cell_volume_m3
    spectrum = validated_optical_spectrum(volume_m3,spectrum)
    counts = cell_diameter_counts(parcels,grid)
    return population_field_optics(counts,volume_m3,spectrum,solve)


def population_field_optics(counts, volume_m3, spectrum, solve, *, hierarchical=False):
    """Shared exact-size optical preparation for admitted cell populations."""
    if solve is None:
        solve = cache(mie_sphere)
    cross_section = _cross_section_lookup(solve)
    return {cell: _bulk_from_counts(row, volume_m3*(8**cell[0] if hierarchical else 1),
                                   spectrum, solve, cross_section=cross_section)
            for cell, row in counts.items()}


def hierarchical_optics(leaves, grid, spectrum, *, solve=None):
    """Piecewise-constant independent-sphere coefficients on disjoint leaves.

    Counts are integrated populations, not densities. Each leaf is divided
    by its physical volume. Geometry and physical reconstruction admission
    remain the caller's responsibility; this does not reconstruct emission.
    """
    from .reconstruction import dyadic_groups
    groups = dyadic_groups(grid, leaves)
    volume = grid.cell_volume_m3
    spectrum = validated_optical_spectrum(volume, spectrum)
    if groups and not isfinite(volume*8**max(groups)):
        raise ValueError("Hierarchical leaf volume outside representable range")
    return population_field_optics(leaves, volume, spectrum, solve, hierarchical=True)
