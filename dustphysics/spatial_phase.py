"""Exact-size, spatially varying Mie mixtures via native Mitsuba-family blends.

Every unique scattering sphere is tabulated once. Internal nodes contain
conditional scattering-cross-section weights, not particle-number fractions.
Only the upstream tabphase/blendphase plugins evaluate and sample directions.
"""
from dataclasses import dataclass
from math import fsum, isfinite, pi, prod
from .coupling import cell_diameter_counts, BulkOptics, MAX_PHASE_PARCELS
from .scattering import SphereCase, mie_cross_sections, population_cross_sections
from .phase import phase_from_weights
from .transport import make_volume, native_grid_volume, medium, native_fraction, MAX_OPTICAL_VOLUME_BYTES, make_packed_volume, native_sparse_volume

# Bounds on Python-side preparation, separate from native renderer allocations.
MAX_PHASE_TABLE_VALUES = 4_000_000

@dataclass(frozen=True)
class SpatialPhaseModel:
    volume: object
    phase: dict
    component_count: int
    weight_bytes: int

def _prepare(parcels, grid, sample, initial_intervals, max_intervals,
             tolerance, max_components, max_weight_bytes, *, exact, max_parcels, max_volume_bytes, max_table_values, solve=mie_cross_sections, hierarchical=False):
    """Shared physical cross sections and sparse scattering weights."""
    if type(max_components) is not int or max_components < 1:
        raise ValueError("max_components must be a positive integer")
    if type(max_weight_bytes) is not int or max_weight_bytes < 0:
        raise ValueError("max_weight_bytes must be a nonnegative integer")
    if (type(initial_intervals) is not int or type(max_intervals) is not int or
            initial_intervals < 2 or max_intervals < 2*initial_intervals or
            not isfinite(tolerance) or not 0 < tolerance < 1):
        raise ValueError("Require valid nested phase resolutions and tolerance")
    if any(type(v) is not int or v <= 0 for v in (max_parcels,max_volume_bytes,max_table_values)):
        raise ValueError("Require positive integer phase resource limits")
    if hierarchical:
        from .reconstruction import dyadic_groups
        if len(parcels)*16+8 > max_volume_bytes:
            raise ValueError("Packed optical volume budget exceeded")
        dyadic_groups(grid,parcels)
        counts = parcels
        if sum(map(len,counts.values())) > max_parcels:
            raise ValueError("Hierarchical population entry budget exceeded")
        if counts and not isfinite(grid.cell_volume_m3*8**max(key[0] for key in counts)):
            raise ValueError("Hierarchical leaf volume outside representable range")
        if any(not isfinite(d) or d<=0 or not isfinite(n) or n<0
               for row in counts.values() for d,n in row.items()):
            raise ValueError("Invalid diameter population")
    else:
        if prod(grid.shape)*8 > max_volume_bytes:
            raise ValueError("Dense optical volume budget exceeded")
        counts=cell_diameter_counts(parcels,grid,max_parcels=max_parcels)
    sizes = sorted({d for row in counts.values() for d in row})
    if exact and len(sizes)>max_components:
        raise ValueError("Exact-size component budget exceeded")
    properties = {}
    for d in sizes:
        case = SphereCase(d/2,sample.wavelength_m,sample.n,sample.k)
        cross,g = solve(case)
        properties[d] = (case,cross,g)
    sizes = [d for d in sizes if properties[d][1][2]>0]
    coefficients = {}
    # Sparse local scattering cross sections; aggregate extinction/albedo from
    # the very same upstream evaluations used to form the phase weights.
    weights = {d:{} for d in sizes}
    cross_sections={d:entry[1] for d,entry in properties.items()}
    volume=grid.cell_volume_m3
    for cell,row in counts.items():
        totals=population_cross_sections(row,cross_sections)
        coefficients[cell] = [BulkOptics(sample.wavelength_m,
                                         *(v/(volume*8**cell[0] if hierarchical else volume) for v in totals))]
        for d,n in row.items():
            if d in weights:
                weight = n*properties[d][1][2]
                if weight:
                    weights[d][cell] = weight
    return coefficients, properties, weights

def blend_phases(grid, leaves, *, max_components, max_weight_bytes, sparse_index=None):
    """Exact conditional mixtures using occupied-support native weight grids.

    Outside a node's scattering support its weight is immaterial: the
    ancestor selects that node with probability zero. Empty root cells have
    zero scattering. Crop each node to its occupied bounding box without
    changing the physical cell size or nearest reconstruction. Count actual
    float32 grid bytes, and reject before each allocation would exceed budget.
    """
    import numpy as np
    from .coupling import UniformGrid
    if len(leaves)>max_components:
        raise ValueError("Phase component budget exceeded")
    used = 0

    def build(items):
        nonlocal used
        if len(items)==1:
            return items[0]
        mid = len(items)//2
        left,lw = build(items[:mid])
        right,rw = build(items[mid:])
        merged = {cell:fsum((lw.get(cell,0.0),rw.get(cell,0.0)))
                  for cell in lw.keys() | rw.keys()}
        if sparse_index is not None:
            # The plugin currently stores a separate index per field. Account
            # for the full transfer rows, rather than claiming shared GPU storage.
            required = max(1,len(sparse_index.keys))*24
            if used+required > max_weight_bytes:
                raise ValueError("Sparse phase weight transfer budget exceeded")
            used += required
            field = native_fraction([rw.get(key,0.)/merged[key] if merged.get(key,0.) else 0.
                                     for key in sparse_index.ordered_leaves()],
                                    quantity="Phase mixture weight")
            return {"type":"blendphase","phase_0":left,"phase_1":right,
                    "weight":native_sparse_volume(grid,sparse_index,field,
                                                  max_transfer_bytes=required)},merged
        if merged:
            lower = tuple(min(cell[i] for cell in merged) for i in range(3))
            upper = tuple(max(cell[i] for cell in merged) for i in range(3))
            shape = tuple(b-a+1 for a,b in zip(lower,upper))
        else:
            lower,shape = (0,0,0),(1,1,1)
        required = prod(shape)*np.dtype(np.float32).itemsize
        if used+required>max_weight_bytes:
            raise ValueError("Dense phase weight budget exceeded")
        used += required
        subgrid = UniformGrid(tuple(a+i*h for a,i,h in zip(grid.origin_m,lower,grid.spacing_m)),
                              grid.spacing_m,shape)
        field = np.zeros(tuple(reversed(shape))+(1,),dtype=np.float32)
        for cell,total in merged.items():
            if total>0:
                local = tuple(i-a for i,a in zip(cell,lower))
                field[tuple(reversed(local))+(0,)]=native_fraction(rw.get(cell,0.0)/total,
                                                                  quantity="Phase mixture weight")
        return {"type":"blendphase","phase_0":left,"phase_1":right,
                "weight":native_grid_volume(subgrid,field)},merged

    phase = build(leaves)[0] if leaves else {"type":"isotropic"}
    return phase,used

def spatial_phase_medium(parcels, grid, sample, *, initial_intervals,
                         max_intervals, tolerance, max_components,
                         max_weight_bytes, time_convention=None, angular_grid="uniform",
                         max_parcels=MAX_PHASE_PARCELS, max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES,
                         max_table_values=MAX_PHASE_TABLE_VALUES, preparation=None,
                         hierarchical=False):
    """Exact-size native phase tree; explicit convention selects full Stokes.

    hierarchical=True accepts disjoint leaf diameter counts and explicitly
    requests the experimental native sparse phase plugin. max_parcels then
    bounds stored diameter/leaf entries, not original computational parcels.
    No dense fallback.
    """
    if type(hierarchical) is not bool:
        raise ValueError("Require boolean hierarchical")
    if angular_grid not in ("uniform","adaptive") or (angular_grid=="adaptive" and time_convention is None):
        raise ValueError("Adaptive angular grid requires explicit polarized transport")
    coefficients,properties,weights = _prepare(parcels,grid,sample,initial_intervals,
        max_intervals,tolerance,max_components,max_weight_bytes,exact=True,max_parcels=max_parcels,
        max_volume_bytes=max_volume_bytes,max_table_values=max_table_values,
        solve=mie_cross_sections if preparation is None else preparation.cross_sections,
        hierarchical=hierarchical)
    count = len(weights)
    if count>max_components:
        raise ValueError("Phase component budget exceeded")
    if max_intervals+1 > max_table_values or count*(max_intervals+1)*(1 if time_convention is None else 16) > max_table_values:
        raise ValueError("Phase angular table budget exceeded")
    build_volume = make_packed_volume if hierarchical else make_volume
    volume = build_volume(grid,sample.wavelength_m,coefficients,max_volume_bytes=max_volume_bytes)
    leaves = []
    for d,local in weights.items():
        case,cross,g = properties[d]
        if preparation is not None:
            phase=preparation.phase_config(case,g,initial_intervals,max_intervals,tolerance,
                                          time_convention=time_convention,angular_grid=angular_grid)
        elif time_convention is None:
            table = phase_from_weights(sample.wavelength_m,[(case,1.0,g)],
                                       initial_intervals,max_intervals,tolerance)
            phase = table.mitsuba_config()
        else:
            from .polarization import refined_mueller_config, adaptive_mueller_config
            build_phase = adaptive_mueller_config if angular_grid=="adaptive" else refined_mueller_config
            phase = build_phase(sample.wavelength_m,[(case,1.0,g)],
                                           initial_intervals,max_intervals,tolerance,
                                           time_convention=time_convention)
        leaves.append((phase,local))
    phase,required = blend_phases(grid,leaves,max_components=max_components,max_weight_bytes=max_weight_bytes,
                                  sparse_index=volume.index if hierarchical else None)
    return SpatialPhaseModel(volume,phase,count,required)

def _add_table(previous, values, weight):
    """Sum two piecewise-linear tables on the finer nested cosine grid."""
    import numpy as np
    values = np.asarray(values,dtype=np.float64)
    if previous is None:
        return weight*values
    if len(previous)!=len(values):
        n = max(len(previous),len(values))
        if (n-1)%(min(len(previous),len(values))-1):
            raise ValueError("Phase tables must have nested angular grids")
        x = np.linspace(-1,1,n)
        if len(previous)!=n:
            previous = np.interp(x,np.linspace(-1,1,len(previous)),previous)
        if len(values)!=n:
            values = np.interp(x,np.linspace(-1,1,len(values)),values)
    return previous+weight*values

def compressed_spatial_phase_medium(parcels, grid, sample, *, initial_intervals,
                                    max_intervals, tolerance, max_components,
                                    max_weight_bytes, max_parcels=MAX_PHASE_PARCELS,
                                    max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES,
                                    max_table_values=MAX_PHASE_TABLE_VALUES):
    """One mixture table per scattering cell, with exact-size input evaluation.

    Piecewise-linear angular tables are combined algebraically on nested grids.
    No diameter quantization or spatial homogenization is introduced. Each
    unique sphere is evaluated once and then discarded. Local tables inherit
    the empirical single-sphere angular refinement diagnostics; the blend uses
    the same native plugins as the exact-size representation. The number of
    renderer leaves is bounded by occupied scattering cells, not diameter count.
    """
    import numpy as np
    from .phase import PhaseTable
    coefficients,properties,weights = _prepare(parcels,grid,sample,initial_intervals,
        max_intervals,tolerance,max_components,max_weight_bytes,exact=False,max_parcels=max_parcels,
        max_volume_bytes=max_volume_bytes,max_table_values=max_table_values)
    totals = {}
    for local in weights.values():
        for cell,weight in local.items():
            totals.setdefault(cell,[]).append(weight)
    totals = {cell:fsum(values) for cell,values in totals.items()}
    count = len(totals)
    if count>max_components:
        raise ValueError("Phase component budget exceeded")
    if max_intervals+1 > max_table_values or count*(max_intervals+1) > max_table_values:
        raise ValueError("Phase angular table budget exceeded")
    volume = make_volume(grid,sample.wavelength_m,coefficients,max_volume_bytes=max_volume_bytes)
    tables = {}
    diagnostics = {}
    for d,local in weights.items():
        if not local:
            continue
        case,cross,g = properties[d]
        table = phase_from_weights(sample.wavelength_m,[(case,1.0,g)],
                                   initial_intervals,max_intervals,tolerance)
        for cell,weight in local.items():
            fraction = weight/totals[cell]
            tables[cell] = _add_table(tables.get(cell),table.values,fraction)
            diag = diagnostics.setdefault(cell,[0.,0.,0.,0.])
            for i,value in enumerate((table.normalization_error,table.asymmetry_error,
                                      table.refinement_l1,table.reference_asymmetry)):
                diag[i] += fraction*value
    leaves = []
    for cell,values in sorted(tables.items()):
        integral = float(2*pi*np.trapezoid(values,np.linspace(-1,1,len(values))))
        if not isfinite(integral) or abs(integral-1)>1e-10:
            raise ValueError("Compressed phase normalization lost")
        table = PhaseTable(sample.wavelength_m,tuple(map(float,values/integral)),
                           *diagnostics[cell])
        leaves.append((table.mitsuba_config(),{cell:totals[cell]}))
    phase,required = blend_phases(grid,leaves,max_components=max_components,max_weight_bytes=max_weight_bytes)
    return SpatialPhaseModel(volume,phase,count,required)

def native_spatial_medium(*args,**kwargs):
    model = spatial_phase_medium(*args,**kwargs)
    return medium(model.volume,model.phase)
