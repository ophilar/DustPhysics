"""Candidate conservative finite-volume tent reconstruction.

Only fully supported kernels in a declared fluid box are admitted. This is a
numerical reconstruction primitive, not a calibrated bandwidth or wall model.
"""
from itertools import product
from math import ceil, floor, fsum, isfinite, prod, ulp


def tent_integral(left, right):
    """Integral of max(1-|x|,0) on [left,right], without CDF cancellation."""
    a, b = max(-1., left), min(1., right)
    if b <= a:
        return 0.
    if b <= 0:
        return (b-a)*(1+(a+b)/2)
    if a >= 0:
        return (b-a)*(1-(a+b)/2)
    return -a*(1+a/2)+b*(1-b/2)


def tent_cell_weights(position, grid, bandwidth_m, *, max_cells):
    """Integrate one separable tent over sparse cells of an existing grid.

    Bandwidth is a physical half-width, independent of output spacing. The
    caller must establish that the support is entirely fluid; box boundaries
    are rejected rather than clipped and silently renormalized.
    """
    if len(position) != 3 or len(bandwidth_m) != 3:
        raise ValueError("Require three-dimensional position and bandwidth")
    if type(max_cells) is not int or max_cells < 1:
        raise ValueError("Require positive kernel cell budget")
    axes = []
    for x, a, s, n, h in zip(position, grid.origin_m, grid.spacing_m, grid.shape, bandwidth_m):
        if not isfinite(x) or not isfinite(h) or h <= 0:
            raise ValueError("Require finite position and positive bandwidth")
        q, r = (x-a)/s, h/s
        lo, hi = q-r, q+r
        if not all(isfinite(v) for v in (q, r, lo, hi)) or not lo < q < hi:
            raise ValueError("Kernel support is not numerically representable")
        if lo < 0 or hi > n:
            raise ValueError("Kernel support crosses grid boundary")
        axes.append((q, r, range(floor(lo), ceil(hi))))
    if prod(len(indices) for _, _, indices in axes) > max_cells:
        raise ValueError("Kernel cell budget exceeded")
    rows = [[(i, tent_integral((i-q)/r, (i+1-q)/r)) for i in indices]
            for q, r, indices in axes]
    weights = {tuple(i for i, _ in entry): prod(w for _, w in entry)
               for entry in product(*rows)}
    weights = {cell: w for cell, w in weights.items() if w > 0}
    total = fsum(weights.values())
    if abs(total-1) > 64*ulp(1.):
        raise ArithmeticError("Kernel integral failed conservation")
    return {cell: w/total for cell, w in weights.items()}


def reconstruct_counts(parcels, grid, *, bandwidth, admit_support,
                       max_parcels, max_contributions):
    """Sparse size-resolved multiplicities, preserving every admitted diameter.

    bandwidth(parcel) supplies physical half-widths. admit_support(parcel, h)
    must establish fluid support from geometry. This candidate does not infer
    wall geometry, material properties, or temperature-dependent emission.
    The contribution limit bounds the sparse accumulator before allocation.
    """
    if any(type(v) is not int or v < 1 for v in (max_parcels, max_contributions)):
        raise ValueError("Require positive reconstruction budgets")
    counts = {}
    used = 0
    for index, parcel in enumerate(parcels, 1):
        if index > max_parcels:
            raise ValueError("Parcel budget exceeded")
        if not parcel.multiplicity:
            continue
        h = bandwidth(parcel)
        if not admit_support(parcel, h):
            raise ValueError("Kernel support not admitted by fluid geometry")
        weights = tent_cell_weights(parcel.position_m, grid, h,
                                    max_cells=max_contributions-used)
        used += len(weights)
        for cell, weight in weights.items():
            value = parcel.multiplicity*weight
            if not isfinite(value) or value <= 0:
                raise ArithmeticError("Weighted multiplicity not representable")
            counts.setdefault(cell, {}).setdefault(parcel.diameter_m, []).append(value)
    return {cell: {d: fsum(values) for d, values in row.items()}
            for cell, row in counts.items()}, used
