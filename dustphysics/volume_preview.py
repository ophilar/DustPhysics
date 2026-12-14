"""Bounded display-only projection of solid-volume dyadic leaves.

The physical optical and thermal fields remain independent of this preview.
"""
from math import fsum, isfinite, prod

from .reconstruction import dyadic_groups


def display_level(grid, *, max_voxels):
    """Finest aligned dyadic display level within the explicit cell budget."""
    if type(max_voxels) is not int or max_voxels < 1:
        raise ValueError("Require positive display voxel budget")
    shape = tuple(grid.shape)
    level = 0
    while prod(shape) > max_voxels:
        if any(n % 2 for n in shape):
            raise ValueError("No aligned display level fits voxel budget")
        shape = tuple(n//2 for n in shape)
        level += 1
    return level


def density_preview(grid, solid_volumes, *, level, reference_fraction,
                    max_bytes, max_updates):
    """Project integrated leaf solid volumes onto a regular display grid.

    Fine leaves accumulate into their parent display cell; coarse leaves
    deposit uniformly into their descendants. No intermediate fine grid is
    allocated. Return normalized float16 ZYX values and display metadata.
    The byte limit covers the float64 accumulator and float16 result, not
    Python overhead or transient reductions. Display clipping/rounding are
    reported separately from conservation in the physical accumulator.
    """
    import numpy as np

    if type(level) is not int or not 0 <= level < min(grid.shape).bit_length():
        raise ValueError("Invalid preview level")
    scale = 2**level
    if any(n % scale for n in grid.shape):
        raise ValueError("Grid must align with display level")
    if not isfinite(reference_fraction) or not 0 < reference_fraction <= 1:
        raise ValueError("Require a fixed positive display fraction reference")
    shape = tuple(n//scale for n in grid.shape)
    required = prod(shape)*10
    if type(max_bytes) is not int or max_bytes < required:
        raise ValueError("Preview array byte budget exceeded")
    if type(max_updates) is not int or max_updates < 1:
        raise ValueError("Require positive preview update budget")
    cell_volume = grid.cell_volume_m3*scale**3
    if not isfinite(cell_volume) or cell_volume <= 0:
        raise ValueError("Unrepresentable preview cell volume")
    dyadic_groups(grid, solid_volumes)
    used = 0
    for (depth, _), volume in solid_volumes.items():
        leaf_volume = grid.cell_volume_m3*8**depth
        if not isfinite(leaf_volume) or not isfinite(volume) or not 0 <= volume < leaf_volume:
            raise ValueError("Invalid solid volume in preview leaf")
        if volume:
            used += 8**max(0,depth-level)
            if used > max_updates:
                raise ValueError("Preview update budget exceeded")
    total = fsum(solid_volumes.values())
    field = np.zeros(tuple(reversed(shape)), dtype=np.float64)
    for (depth, cell), volume in solid_volumes.items():
        if not volume:
            continue
        if depth <= level:
            ratio = 2**(level-depth)
            field[tuple(i//ratio for i in reversed(cell))] += volume
        else:
            ratio = 2**(depth-level)
            region = tuple(slice(i*ratio,(i+1)*ratio) for i in reversed(cell))
            share = volume/ratio**3
            if share == 0:
                raise ArithmeticError("Preview deposition underflow")
            field[region] += share
    deposited = float(field.sum(dtype=np.float64))
    if not isfinite(deposited) or (total and not deposited):
        raise ArithmeticError("Preview deposition outside representable range")
    field /= cell_volume
    if not np.all(np.isfinite(field) & (field >= 0) & (field < 1)):
        raise ArithmeticError("Invalid projected solid-volume fraction")
    saturated = int(np.count_nonzero(field > reference_fraction))
    np.minimum(field, reference_fraction, out=field)
    clipped = float(field.sum(dtype=np.float64))*cell_volume
    field /= reference_fraction
    with np.errstate(under="ignore"):
        display = field.astype(np.float16)
    vanished = int(np.count_nonzero((field > 0) & (display == 0)))
    encoded = float(display.sum(dtype=np.float64))*reference_fraction*cell_volume
    display.flags.writeable = False
    return display, dict(shape_xyz=shape, origin_m=grid.origin_m,
        voxel_size_m=tuple(h*scale for h in grid.spacing_m),
        reference_fraction=reference_fraction, input_solid_volume_m3=total,
        deposited_solid_volume_m3=deposited,
        relative_deposition_error=abs(deposited-total)/total if total else 0.,
        clipped_solid_volume_m3=clipped, encoded_solid_volume_m3=encoded,
        saturated_cells=saturated, underflow_cells=vanished,
        updates=used, array_budget_bytes=required,
        physical_optical_opacity=False)
