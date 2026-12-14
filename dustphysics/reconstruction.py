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
    The contribution limit bounds total deposition work; compensated sums
    retain at most two floats per occupied cell/diameter, not per contribution.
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
            row = counts.setdefault(cell, {})
            pair = row.get(parcel.diameter_m)
            if pair is None:
                row[parcel.diameter_m] = [value, 0.]
            else:
                current, correction = pair
                combined = current + value
                # Neumaier compensated summation for nonnegative contributions.
                pair[0] = combined
                pair[1] = correction + ((current-combined)+value if current >= value
                                        else (value-combined)+current)
    for row in counts.values():
        for d, (value, correction) in row.items():
            total = fsum((value, correction))
            if not isfinite(total):
                raise ArithmeticError("Reconstructed multiplicity not representable")
            row[d] = total
    return counts, used


def neighbor_bandwidths(parcels, *, neighbors, min_width_m, max_width_m, max_parcels):
    """Size-resolved k-nearest-other-parcel tent half-widths (L-infinity).

    Returns a lookup by exact (diameter, position). The floor is an explicit
    numerical/physical support assumption; a ceiling violation or too few
    same-size neighbors is unresolved, not silently clipped. Neighbor count
    measures computational sampling, not weighted independent sample size.
    Fluid-support admission is still required by reconstruct_counts.
    """
    import numpy as np
    from scipy.spatial import cKDTree

    if any(type(v) is not int or v < 1 for v in (neighbors, max_parcels)):
        raise ValueError("Require positive neighbor and parcel budgets")
    if not (isfinite(min_width_m) and isfinite(max_width_m)
            and 0 < min_width_m <= max_width_m):
        raise ValueError("Require explicit positive bandwidth bounds")
    groups = {}
    for index, parcel in enumerate(parcels, 1):
        if index > max_parcels:
            raise ValueError("Parcel budget exceeded")
        if parcel.multiplicity:
            groups.setdefault(parcel.diameter_m, []).append(tuple(parcel.position_m))
    result = {}
    for diameter, positions in groups.items():
        if len(positions) <= neighbors:
            raise ValueError(f"Insufficient same-size neighbors for diameter {diameter}")
        points = np.asarray(positions, dtype=float)
        # Query only the required order statistic, not an N-by-k array.
        distances, _ = cKDTree(points).query(points, k=[neighbors+1], p=np.inf)
        for position, distance in zip(positions, distances[:, 0]):
            width = max(float(distance), min_width_m)
            if not isfinite(width) or width > max_width_m:
                raise ValueError(f"Unresolved neighborhood within bandwidth ceiling for diameter {diameter}")
            result[diameter, position] = (width,)*3
    return result


def adaptive_cells(counts, grid, *, max_level, relative_volume_l1, admit_cell):
    """Conservatively coarsen a sparse fine field into disjoint dyadic leaves.

    Keys are (level, cell); the represented side is 2**level fine cells.
    Each leaf stores exact-size expected counts, uniformly distributed within
    the leaf. The global relative solid-volume L1 upper bound includes each
    merge's per-size change (triangle inequality); it compares with the supplied
    fine field, not physical truth. Missing children represent zero counts.
    admit_cell(level, cell) must certify the entire candidate leaf is fluid.
    This compresses an existing field, not an adaptive kernel traversal.
    """
    if type(max_level) is not int or max_level < 0:
        raise ValueError("Require nonnegative integer maximum level")
    if not isfinite(relative_volume_l1) or not 0 <= relative_volume_l1 <= 2:
        raise ValueError("Require relative L1 budget in [0, 2]")
    if any(n % (2**max_level) for n in grid.shape):
        raise ValueError("Grid shape must align with maximum dyadic level")
    leaves = {}
    for cell, row in counts.items():
        if len(cell) != 3 or any(type(i) is not int or not 0 <= i < n
                                 for i, n in zip(cell, grid.shape)):
            raise ValueError("Invalid fine cell index")
        if any(not isfinite(d) or d <= 0 or not isfinite(v) or v < 0 for d, v in row.items()):
            raise ValueError("Invalid population")
        positive = {d: v for d, v in row.items() if v}
        if positive:
            if not admit_cell(0, cell):
                raise ValueError("Fine cell not admitted by fluid geometry")
            leaves[0, cell] = positive
    # The common pi/6 factor cancels. The ratio weights each exact size by
    # its represented solid volume, not the number of physical particles.
    total = fsum(v*d**3 for row in leaves.values() for d, v in row.items())
    if not isfinite(total) or (leaves and total <= 0):
        raise ArithmeticError("Unrepresentable solid volume")
    budget = relative_volume_l1*total
    spent = 0.
    for level in range(max_level):
        groups = {}
        for (depth, cell), row in leaves.items():
            if depth == level:
                parent = tuple(i//2 for i in cell)
                groups.setdefault(parent, {})[cell] = row
        proposals = []
        # A parent can merge only if it contains no finer active leaves.
        blocked = {tuple(i//(2**(level+1-depth)) for i in cell)
                   for depth, cell in leaves if depth < level}
        for parent, children in groups.items():
            if parent in blocked or not admit_cell(level+1, parent):
                continue
            sizes = {d for row in children.values() for d in row}
            merged = {d: fsum(row.get(d, 0.) for row in children.values()) for d in sizes}
            error = fsum(d**3*(fsum(abs(row.get(d, 0.)-value/8)
                                    for row in children.values())
                               +(8-len(children))*value/8)
                         for d, value in merged.items())
            proposals.append((error, parent, merged))
        for error, parent, merged in sorted(proposals, key=lambda p: (p[0], p[1])):
            if fsum((spent, error)) > budget:
                break
            for cell in groups[parent]:
                del leaves[level, cell]
            leaves[level+1, parent] = merged
            spent = fsum((spent, error))
    return leaves, spent/total if total else 0.
