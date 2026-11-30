"""Exact-size, spatially varying scalar Mie mixtures via native Mitsuba blends.

Every unique scattering sphere is tabulated once. Internal nodes contain
conditional scattering-cross-section weights, not particle-number fractions.
Only the upstream tabphase/blendphase plugins evaluate and sample directions.
"""
from dataclasses import dataclass
from math import fsum, isfinite, pi, prod
from .coupling import cell_parcels, diameter_counts, BulkOptics
from .scattering import SphereCase, mie_properties
from .phase import phase_from_weights
from .transport import make_volume, native_grid_volume, medium

@dataclass(frozen=True)
class SpatialPhaseModel:
    volume: object
    phase: dict
    component_count: int
    weight_bytes: int

def spatial_phase_medium(parcels, grid, sample, *, initial_intervals,
                         max_intervals, tolerance, max_components,
                         max_weight_bytes):
    """Construct a native medium configuration and its optical volume.

    Explicit limits bound exact-size component count and dense float32 weight
    field storage (not total renderer memory). No automatic diameter binning.
    In non-scattering cells the phase is immaterial; zero-scattering clouds use
    isotropic phase solely as the unused conditional distribution.
    """
    import numpy as np
    if type(max_components) is not int or max_components < 1:
        raise ValueError("max_components must be a positive integer")
    if type(max_weight_bytes) is not int or max_weight_bytes < 0:
        raise ValueError("max_weight_bytes must be a nonnegative integer")
    if (type(initial_intervals) is not int or type(max_intervals) is not int or
            initial_intervals < 2 or max_intervals < 2*initial_intervals or
            not isfinite(tolerance) or not 0 < tolerance < 1):
        raise ValueError("Require valid nested phase resolutions and tolerance")
    counts = {cell:diameter_counts(items) for cell,items in cell_parcels(parcels,grid).items()}
    sizes = sorted({d for row in counts.values() for d in row})
    if len(sizes)>max_components:
        raise ValueError("Exact-size component budget exceeded")
    properties = {}
    for d in sizes:
        case = SphereCase(d/2,sample.wavelength_m,sample.n,sample.k)
        eff,g = mie_properties(case)
        area = pi*case.radius_m**2
        cross = (area*eff.extinction,area*eff.absorption,area*eff.scattering)
        if not all(isfinite(v) and v>=0 for v in cross):
            raise ValueError("Invalid sphere cross sections")
        properties[d] = (case,cross,g)
    sizes = [d for d in sizes if properties[d][1][2]>0]
    required = max(0,len(sizes)-1)*prod(grid.shape)*np.dtype(np.float32).itemsize
    if required>max_weight_bytes:
        raise ValueError("Dense phase weight budget exceeded")
    coefficients = {}
    # Sparse local scattering cross sections; aggregate extinction/albedo from
    # the very same upstream evaluations used to form the phase weights.
    weights = {d:{} for d in sizes}
    for cell,row in counts.items():
        totals = tuple(fsum(n*properties[d][1][i] for d,n in row.items())
                       for i in range(3))
        coefficients[cell] = [BulkOptics(sample.wavelength_m,
                                         *(v/grid.cell_volume_m3 for v in totals))]
        for d,n in row.items():
            if d in weights:
                weight = n*properties[d][1][2]
                if weight:
                    weights[d][cell] = weight
    volume = make_volume(grid,sample.wavelength_m,coefficients)
    if not sizes:
        return SpatialPhaseModel(volume,{"type":"isotropic"},0,0)
    shape = tuple(reversed(grid.shape))+(1,)
    def build(ds):
        if len(ds)==1:
            d = ds[0]
            case,cross,g = properties[d]
            table = phase_from_weights(sample.wavelength_m,[(case,1.0,g)],
                                       initial_intervals,max_intervals,tolerance)
            return table.mitsuba_config(),weights[d]
        mid = len(ds)//2
        left,lw = build(ds[:mid])
        right,rw = build(ds[mid:])
        field = np.zeros(shape,dtype=np.float32)
        merged = {}
        for cell in lw.keys() | rw.keys():
            r = rw.get(cell,0.0)
            total = fsum((lw.get(cell,0.0),r))
            merged[cell] = total
            field[tuple(reversed(cell))+(0,)] = r/total
        return {"type":"blendphase","phase_0":left,"phase_1":right,
                "weight":native_grid_volume(grid,field)},merged
    config,_ = build(sizes)
    return SpatialPhaseModel(volume,config,len(sizes),required)

def native_spatial_medium(*args,**kwargs):
    model = spatial_phase_medium(*args,**kwargs)
    return medium(model.volume,model.phase)
