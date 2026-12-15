"""Candidate conservative finite-volume tent reconstruction.

Only fully supported kernels in a declared fluid box are admitted. This is a
numerical reconstruction primitive, not a calibrated bandwidth or wall model.
"""
from itertools import product
from math import ceil, floor, fsum, isfinite, prod, ulp


class ReconstructionBudgetExceeded(ValueError):
    """Declared deposition-work limit reached, not a geometry failure."""


def tent_integral(left, right):
    """Integral of max(1-|x|,0) on [left,right], without CDF cancellation."""
    a, b = max(-1., left), min(1., right)
    if b <= a:
        return 0.
    if b <= 0:
        return (b-a)*((a+1)+(b+1))/2
    if a >= 0:
        return (b-a)*((1-a)+(1-b))/2
    return -a*(1+a/2)+b*(1-b/2)


def tent_cell_weights(position, grid, bandwidth_m, *, max_cells, level=0):
    """Integrate one separable tent over sparse cells of an existing grid.

    Bandwidth is a physical half-width, independent of output spacing. The
    caller must establish that the support is entirely fluid; box boundaries
    are rejected rather than clipped and silently renormalized.
    """
    if len(position) != 3 or len(bandwidth_m) != 3:
        raise ValueError("Require three-dimensional position and bandwidth")
    if type(max_cells) is not int or max_cells < 1:
        raise ValueError("Require positive kernel cell budget")
    if type(level) is not int or not 0 <= level < min(grid.shape).bit_length():
        raise ValueError("Invalid dyadic level")
    scale = 2**level
    if any(n % scale for n in grid.shape):
        raise ValueError("Grid shape must align with dyadic level")
    axes = []
    for x, a, s, n, h in zip(position, grid.origin_m, grid.spacing_m, grid.shape, bandwidth_m):
        s, n = s*scale, n//scale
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
        raise ReconstructionBudgetExceeded("Kernel cell budget exceeded")
    rows = [[(i, tent_integral((i-q)/r, (i+1-q)/r)) for i in indices]
            for q, r, indices in axes]
    weights = {tuple(i for i, _ in entry): prod(w for _, w in entry)
               for entry in product(*rows)}
    weights = {cell: w for cell, w in weights.items() if w > 0}
    total = fsum(weights.values())
    if abs(total-1) > 64*ulp(1.):
        raise ArithmeticError("Kernel integral failed conservation")
    return {cell: w/total for cell, w in weights.items()}


def population_key(parcel, preserve_temperature):
    diameter = parcel.diameter_m
    if not isfinite(diameter) or diameter <= 0 or not isfinite(parcel.multiplicity) or parcel.multiplicity < 0:
        raise ValueError("Invalid parcel population")
    if preserve_temperature:
        temperature = getattr(parcel, "temperature_k", None)
        if temperature is None or not isfinite(temperature) or temperature <= 0:
            raise ValueError("Require positive finite parcel temperature")
        return diameter, temperature
    return diameter


def solid_weight(population, preserve_temperature):
    return (population[0] if preserve_temperature else population)**3


def reconstruct_counts(parcels, grid, *, bandwidth, admit_support,
                       max_parcels, max_contributions, preserve_temperature=False):
    """Sparse size-resolved multiplicities, preserving every admitted diameter.

    bandwidth(parcel) supplies physical half-widths. admit_support(parcel, h)
    must establish fluid support from geometry. This candidate does not infer
    wall geometry, material properties, or temperature-dependent emission.
    The contribution limit bounds total deposition work; compensated sums
    retain at most two floats per occupied cell/diameter, not per contribution.
    """
    if any(type(v) is not int or v < 1 for v in (max_parcels, max_contributions)):
        raise ValueError("Require positive reconstruction budgets")
    if type(preserve_temperature) is not bool:
        raise ValueError("Require boolean preserve_temperature")
    counts = {}
    used = 0
    for index, parcel in enumerate(parcels, 1):
        if index > max_parcels:
            raise ValueError("Parcel budget exceeded")
        population = population_key(parcel, preserve_temperature)
        if not parcel.multiplicity:
            continue
        h = bandwidth(parcel)
        if not admit_support(parcel, h):
            raise ValueError("Kernel support not admitted by fluid geometry")
        if used >= max_contributions:
            raise ReconstructionBudgetExceeded("Contribution budget exceeded")
        weights = tent_cell_weights(parcel.position_m, grid, h,
                                    max_cells=max_contributions-used)
        used += len(weights)
        for cell, weight in weights.items():
            value = parcel.multiplicity*weight
            if not isfinite(value) or value <= 0:
                raise ArithmeticError("Weighted multiplicity not representable")
            row = counts.setdefault(cell, {})
            pair = row.get(population)
            if pair is None:
                row[population] = [value, 0.]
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


def adaptive_cells(counts, grid, *, max_level, relative_volume_l1, admit_cell, preserve_temperature=False):
    """Conservatively coarsen a sparse fine field into disjoint dyadic leaves.

    Keys are (level, cell); the represented side is 2**level fine cells.
    Each leaf stores exact-size expected counts, uniformly distributed within
    the leaf. The global relative solid-volume L1 upper bound includes each
    merge's per-size change (triangle inequality); it compares with the supplied
    fine field, not physical truth. Missing children represent zero counts.
    admit_cell(level, cell) must certify the entire candidate leaf is fluid.
    This compresses an existing field, not an adaptive kernel traversal.
    """
    if type(max_level) is not int or not 0 <= max_level < min(grid.shape).bit_length():
        raise ValueError("Invalid maximum dyadic level")
    if not isfinite(relative_volume_l1) or not 0 <= relative_volume_l1 <= 2:
        raise ValueError("Require relative L1 budget in [0, 2]")
    if any(n % (2**max_level) for n in grid.shape):
        raise ValueError("Grid shape must align with maximum dyadic level")
    if type(preserve_temperature) is not bool:
        raise ValueError("Require boolean preserve_temperature")
    leaves = {}
    for cell, row in counts.items():
        if len(cell) != 3 or any(type(i) is not int or not 0 <= i < n
                                 for i, n in zip(cell, grid.shape)):
            raise ValueError("Invalid fine cell index")
        for key, number in row.items():
            if preserve_temperature:
                if not isinstance(key, tuple) or len(key) != 2:
                    raise ValueError("Require diameter and temperature population key")
                diameter, temperature = key
                if not isfinite(temperature) or temperature <= 0:
                    raise ValueError("Invalid thermal population")
            else:
                diameter = key
            if not isfinite(diameter) or diameter <= 0 or not isfinite(number) or number < 0:
                raise ValueError("Invalid population")
        positive = {d: v for d, v in row.items() if v}
        if positive:
            if not admit_cell(0, cell):
                raise ValueError("Fine cell not admitted by fluid geometry")
            leaves[0, cell] = positive
    # The common pi/6 factor cancels. The ratio weights each exact size by
    # its represented solid volume, not the number of physical particles.
    total = fsum(v*solid_weight(d,preserve_temperature) for row in leaves.values() for d, v in row.items())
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
            error = fsum(solid_weight(d,preserve_temperature)*(fsum(abs(row.get(d, 0.)-value/8)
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


def tent_axis_stats(q, r, scale, i):
    a, b = (i*scale-q)/r, ((i+1)*scale-q)/r
    integral = tent_integral(a, b)
    if not integral:
        return 0., 0., 0.
    low = max(0., 1-max(abs(a), abs(b)))
    high = max(0., 1-min(abs(a), abs(b))) if a*b > 0 else 1.
    return integral, low*(b-a), high*(b-a)


def combine_box_stats(x, y, z):
    mass = prod((x[0], y[0], z[0]))
    if not mass:
        return 0., 0.
    low = prod((x[1], y[1], z[1]))
    high = prod((x[2], y[2], z[2]))
    # The mean absolute deviation of a bounded density is at most half
    # its range; also bound by twice its excess above the lower density.
    return mass, min(2*mass, max(0., (high-low)/2), max(0., 2*(mass-low)))


def tent_box_stats(axes, level, cell):
    """Kernel probability and density-range L1 bound on one dyadic box."""
    scale = 2**level
    return combine_box_stats(*(tent_axis_stats(q, r, scale, i)
                               for (q, r), i in zip(axes, cell)))


def tent_children_stats(axes, level, cell):
    """Eight child statistics in canonical XYZ product order.

    Evaluate each of six one-dimensional intervals once, rather than
    evaluating the same axis interval in each of four neighboring boxes.
    """
    scale = 2**(level-1)
    axis_pairs = [tuple(tent_axis_stats(q, r, scale, 2*i+j) for j in (0,1))
                  for (q,r),i in zip(axes,cell)]
    return [combine_box_stats(*parts) for parts in product(*axis_pairs)]


def direct_hierarchy(parcels, grid, *, bandwidth, admit_support, admit_cell,
                     max_level, relative_volume_l1, max_parcels, max_contributions,
                     preserve_temperature=False):
    """Deposit directly onto adaptive dyadic leaves without a fine field.

    Each leaf's per-size solid-volume L1 bound is relative to the exact
    integrated tent fine-cell averages, not physical truth. Refinement prioritizes
    geometry and then the largest absolute error contribution; the sum of
    leaf bounds respects the global budget in exact arithmetic. Bounds are floating-point estimates, not certificates.
    Count positive root deposits and all attempted child kernel evaluations.
    With preserve_temperature=True, population keys are exact (diameter, T)
    pairs. The L1 budget still weights solid volume, not optical emission.
    """
    if type(max_level) is not int or not 0 <= max_level < min(grid.shape).bit_length():
        raise ValueError("Invalid maximum dyadic level")
    if any(n % (2**max_level) for n in grid.shape):
        raise ValueError("Grid shape must align with maximum dyadic level")
    if not isfinite(relative_volume_l1) or not 0 <= relative_volume_l1 <= 2:
        raise ValueError("Require relative L1 budget in [0, 2]")
    if any(type(v) is not int or v < 1 for v in (max_parcels, max_contributions)):
        raise ValueError("Require positive reconstruction budgets")
    if type(preserve_temperature) is not bool:
        raise ValueError("Require boolean preserve_temperature")
    roots = {}
    used = 0
    for index, parcel in enumerate(parcels, 1):
        if index > max_parcels:
            raise ValueError("Parcel budget exceeded")
        population = population_key(parcel, preserve_temperature)
        if not parcel.multiplicity:
            continue
        h = bandwidth(parcel)
        if not admit_support(parcel, h):
            raise ValueError("Kernel support not admitted by fluid geometry")
        if used >= max_contributions:
            raise ReconstructionBudgetExceeded("Contribution budget exceeded")
        weights = tent_cell_weights(parcel.position_m, grid, h,
                                    max_cells=max_contributions-used, level=max_level)
        used += len(weights)
        axes = tuple(((x-a)/s, width/s) for x,a,s,width in
                     zip(parcel.position_m, grid.origin_m, grid.spacing_m, h))
        for cell, weight in weights.items():
            n = parcel.multiplicity*weight
            if not isfinite(n) or n <= 0:
                raise ArithmeticError("Weighted multiplicity not representable")
            mass, bound = tent_box_stats(axes, max_level, cell)
            roots.setdefault(cell, []).append((population, axes, n, mass, bound))
    from heapq import heappop, heappush

    frontier, queue, leaves = {}, [], {}
    total = fsum(solid_weight(d,preserve_temperature)*n for entries in roots.values() for d, _, n, _, _ in entries)
    if not isfinite(total) or (roots and total <= 0):
        raise ArithmeticError("Unrepresentable solid volume")
    target = relative_volume_l1*total
    error_sum = 0.
    forced = 0

    def add(level, cell, entries):
        nonlocal error_sum, forced
        admitted = admit_cell(level, cell)
        if level == 0 and not admitted:
            raise ValueError("Fine cell not admitted by fluid geometry")
        if level == 0:
            groups = {}
            for d, _, n, _, _ in entries:
                groups.setdefault(d, []).append(n)
            leaves[level, cell] = {d: fsum(values) for d, values in groups.items()}
            return
        terms = []
        for d, _, n, mass, bound in entries:
            if mass <= 0:
                raise ArithmeticError("Inconsistent kernel support")
            terms.append(solid_weight(d,preserve_temperature)*n*(bound/mass))
        error = fsum(terms)
        key = level, cell
        frontier[key] = entries, error, admitted
        error_sum = fsum((error_sum, error))
        forced += not admitted
        heappush(queue, (admitted, -error, key))

    while roots:
        cell, entries = roots.popitem()
        add(max_level, cell, entries)
    while True:
        # Reconcile incremental rounding at the acceptance boundary.
        if not forced and (error_sum <= target or not queue):
            error_sum = fsum(item[1] for item in frontier.values())
            if error_sum <= target:
                break
        if not queue:
            raise ArithmeticError("Hierarchy error budget unresolved")
        _, _, key = heappop(queue)
        level, cell = key
        entries, error, admitted = frontier.pop(key)
        error_sum = fsum((error_sum, -error))
        forced -= not admitted
        if used+8*len(entries) > max_contributions:
            raise ReconstructionBudgetExceeded("Hierarchy contribution budget exceeded")
        used += 8*len(entries)
        children = [tuple(2*i+j for i,j in zip(cell, offset))
                    for offset in product((0,1), repeat=3)]
        groups = {}
        for d, axes, n, parent, _ in entries:
            stats = tent_children_stats(axes, level, cell)
            child_total = fsum(mass for mass, _ in stats)
            if child_total <= 0 or abs(child_total-parent) > 1e-12*parent:
                raise ArithmeticError("Child kernel integrals failed conservation")
            for child, (weight, bound) in zip(children, stats):
                if weight:
                    value = n*(weight/child_total)
                    if not isfinite(value) or value <= 0:
                        raise ArithmeticError("Weighted multiplicity not representable")
                    groups.setdefault(child, []).append((d, axes, value, weight, bound))
        for child, rows in groups.items():
            add(level-1, child, rows)
    for key, (entries, _, _) in frontier.items():
        groups = {}
        for d, _, n, _, _ in entries:
            groups.setdefault(d, []).append(n)
        leaves[key] = {d: fsum(values) for d, values in groups.items()}
    return leaves, error_sum/total if total else 0., used


def dyadic_groups(grid, leaves):
    """Validate disjoint dyadic leaf keys and group them by level.

    Each leaf index is in units of its own cell size, with the fine grid's
    origin. Missing fine cells are vacuum; overlaps are never admitted.
    """
    groups = {}
    for level, cell in leaves:
        if type(level) is not int or not 0 <= level < min(grid.shape).bit_length():
            raise ValueError("Invalid dyadic leaf level")
        scale = 2**level
        if any(n % scale for n in grid.shape):
            raise ValueError("Grid shape must align with dyadic level")
        if len(cell) != 3 or any(type(i) is not int or not 0 <= i < n//scale
                                 for i, n in zip(cell, grid.shape)):
            raise ValueError("Invalid dyadic leaf index")
        groups.setdefault(level, set()).add(cell)
    levels = sorted(groups)
    for i, level in enumerate(levels):
        for parent_level in levels[i+1:]:
            scale = 2**(parent_level-level)
            parents = groups[parent_level]
            if any(tuple(j//scale for j in cell) in parents for cell in groups[level]):
                raise ValueError("Overlapping dyadic leaves")
    return groups


class PackedDyadicIndex:
    """Contiguous sorted sparse leaf keys, grouped by level for device transfer.

    Keys are row-major indices in the grid at their own level. Offsets delimit
    each level's sorted run; payload rows must follow the same order. No dense
    occupancy array or per-fine-cell index is needed. This is not a GPU plugin.
    """
    def __init__(self, grid, leaves, *, max_bytes):
        import numpy as np
        if type(max_bytes) is not int or max_bytes < 1:
            raise ValueError("Require positive packed index byte budget")
        if prod(grid.shape) > np.iinfo(np.int64).max:
            raise ValueError("Grid exceeds signed 64-bit linear indexing")
        groups = dyadic_groups(grid, leaves)
        levels = sorted(groups)
        count = sum(map(len, groups.values()))
        required = 8*count + 8*(len(levels)+1) + 4*len(levels)
        if required > max_bytes:
            raise ValueError("Packed index byte budget exceeded")
        self.shape = tuple(grid.shape)
        self.levels = np.asarray(levels, dtype=np.int32)
        self.offsets = np.zeros(len(levels)+1, dtype=np.int64)
        self.keys = np.empty(count, dtype=np.int64)
        for k, level in enumerate(levels):
            _, ny, nz = (n//(2**level) for n in self.shape)
            start = int(self.offsets[k])
            stop = start+len(groups[level])
            self.keys[start:stop] = sorted((i*ny+j)*nz+l for i,j,l in groups[level])
            self.offsets[k+1] = stop
        for array in (self.levels, self.offsets, self.keys):
            array.flags.writeable = False

    @property
    def nbytes(self):
        """Transferable array payload only (not Python or device overhead)."""
        return self.levels.nbytes+self.offsets.nbytes+self.keys.nbytes

    def ordered_leaves(self):
        """Yield leaf keys in packed payload order, without a second index."""
        for k, level_value in enumerate(self.levels):
            level = int(level_value)
            _, ny, nz = (n//(2**level) for n in self.shape)
            for linear in self.keys[self.offsets[k]:self.offsets[k+1]]:
                i, rest = divmod(int(linear), ny*nz)
                j, l = divmod(rest, nz)
                yield level, (i,j,l)

    def lookup(self, fine_indices):
        """Vectorized CPU reference: packed row or -1 for vacuum/outside.

        Integer fine-cell indices preserve the existing half-open geometry.
        World-coordinate conversion remains the grid owner's responsibility.
        """
        import numpy as np
        points = np.asarray(fine_indices)
        if points.ndim != 2 or points.shape[1] != 3 or points.dtype.kind not in 'iu':
            raise ValueError("Require an N-by-3 integer fine-cell array")
        result = np.full(len(points), -1, dtype=np.int64)
        # Avoid uint64/int64 promotion to float64 at large exact indices.
        limit = np.asarray(self.shape, dtype=np.uint64 if points.dtype.kind == 'u' else np.int64)
        valid = np.all((points >= 0) & (points < limit), axis=1)
        pending = np.flatnonzero(valid)
        for k, level_value in enumerate(self.levels):
            if not len(pending):
                break
            level = int(level_value)
            scale = 2**level
            _, ny, nz = (n//scale for n in self.shape)
            cells = points[pending].astype(np.int64, copy=False)//scale
            targets = (cells[:,0]*ny+cells[:,1])*nz+cells[:,2]
            start, stop = int(self.offsets[k]), int(self.offsets[k+1])
            keys = self.keys[start:stop]
            indices = np.searchsorted(keys, targets)
            inside = indices < len(keys)
            matches = inside & (keys[np.minimum(indices,len(keys)-1)] == targets)
            result[pending[matches]] = start+indices[matches]
            pending = pending[~matches]
        return result


def select_hierarchy(parcels, grid, *, bandwidth, admit_support, admit_cell,
                     method, max_level, relative_volume_l1, max_parcels,
                     max_contributions, max_leaves, max_population_entries,
                     preserve_temperature=False):
    """Select the fastest feasible measured candidate at a shared L1 budget.

    Auto evaluates both candidates once, with the stated contribution limit
    per candidate. Geometry and numerical errors remain hard failures. The
    output leaf/entry limits are storage proxies, not peak RAM certificates.
    """
    from time import perf_counter
    if method not in ("direct", "posthoc", "auto"):
        raise ValueError("Unknown hierarchy method")
    if any(type(n) is not int or n < 1 for n in
           (max_parcels, max_contributions, max_leaves, max_population_entries)):
        raise ValueError("Require positive hierarchy resource limits")
    from itertools import islice
    parcels = tuple(islice(parcels, max_parcels+1))
    if len(parcels) > max_parcels:
        raise ValueError("Parcel budget exceeded")
    common = dict(bandwidth=bandwidth, admit_support=admit_support,
                  max_parcels=max_parcels, max_contributions=max_contributions,
                  preserve_temperature=preserve_temperature)
    hierarchy = dict(max_level=max_level, relative_volume_l1=relative_volume_l1,
                     admit_cell=admit_cell)
    trials, best, winner = [], None, None
    for name in (("posthoc", "direct") if method == "auto" else (method,)):
        start = perf_counter()
        try:
            if name == "posthoc":
                counts, work = reconstruct_counts(parcels, grid, **common)
                leaves, bound = adaptive_cells(counts, grid, **hierarchy,
                                              preserve_temperature=preserve_temperature)
                del counts
            else:
                leaves, bound, work = direct_hierarchy(parcels, grid, **common, **hierarchy)
        except ReconstructionBudgetExceeded as error:
            trials.append(dict(method=name, seconds=perf_counter()-start,
                               feasible=False, reason=str(error)))
            if method != "auto":
                raise
            continue
        elapsed = perf_counter()-start
        entries = sum(map(len, leaves.values()))
        feasible = (len(leaves) <= max_leaves and entries <= max_population_entries
                    and isfinite(bound) and bound <= relative_volume_l1+1e-12)
        trial = dict(method=name, seconds=elapsed, leaves=len(leaves),
                     population_entries=entries, contributions=work,
                     estimated_volume_l1=bound, feasible=feasible)
        trials.append(trial)
        if feasible and (winner is None or (elapsed, entries, len(leaves), name) <
                         (winner["seconds"], winner["population_entries"], winner["leaves"], winner["method"])):
            best, winner = leaves, trial
        del leaves
    if winner is None:
        raise ValueError("No hierarchy meets declared output and L1 budgets")
    return best, dict(selected_method=winner["method"], trials=trials,
                      contribution_budget_per_candidate=max_contributions,
                      output_leaf_budget=max_leaves, output_population_entry_budget=max_population_entries)
