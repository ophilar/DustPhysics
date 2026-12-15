"""Independent synthetic density benchmark; not a native plume qualification."""
import argparse
import json
from itertools import product
from math import fsum, prod
from pathlib import Path
from random import Random
from time import perf_counter
from types import SimpleNamespace

from dustphysics.reconstruction import adaptive_cells, direct_hierarchy, dyadic_groups, neighbor_bandwidths, reconstruct_counts


def triangular_cdf(x):
    # Exact marginal of Random.triangular(1, 3, 2); independent of kernel code.
    if x <= 1:
        return 0.
    if x <= 2:
        return (x-1)**2/2
    if x < 3:
        return 1-(3-x)**2/2
    return 1.


def density_error(counts, spacing, total):
    actual = {cell: fsum(row.values())/total for cell, row in counts.items()}
    expected = {cell: prod(triangular_cdf((i+1)*spacing)-triangular_cdf(i*spacing)
                           for i in cell) for cell in actual}
    missing = max(0., 1-fsum(expected.values()))
    return fsum(abs(actual[cell]-expected[cell]) for cell in actual)+missing


def hierarchy_errors(leaves, counts, grid, total):
    """Measure both L1 errors on the same fine cells, without expanding leaves.

    Only the independent, equal-size synthetic ensemble is benchmarked here.
    The supplied fine field is a numerical reference, not physical truth.
    Include both fine-reference and analytic mass outside occupied leaves.
    """
    dyadic_groups(grid, leaves)
    reference = {cell: fsum(row.values())/total for cell, row in counts.items()}
    axes = [[triangular_cdf(a+(i+1)*h)-triangular_cdf(a+i*h)
             for i in range(n)] for a,h,n in zip(grid.origin_m,grid.spacing_m,grid.shape)]
    reference_errors, truth_errors, covered_reference, covered_truth = [], [], [], []
    for (level,cell), row in leaves.items():
        scale = 2**level
        ranges = [range(i*scale,(i+1)*scale) for i in cell]
        uniform = fsum(row.values())/(total*scale**3)
        reference_errors.append(fsum(abs(uniform-reference.get(key,0.))
                                     for key in product(*ranges)))
        truth_errors.append(fsum(abs(uniform-prod(axes[a][i] for a,i in enumerate(key)))
                                 for key in product(*ranges)))
        covered_reference.append(fsum(reference.get(key,0.) for key in product(*ranges)))
        covered_truth.append(prod(fsum(axis[i] for i in indices)
                                  for axis,indices in zip(axes,ranges)))
    return (fsum(reference_errors)+max(0.,fsum(reference.values())-fsum(covered_reference)),
            fsum(truth_errors)+max(0.,1-fsum(covered_truth)))


def run(*, parcel_count, seeds, bandwidths_m, max_contributions,
        adaptive=None, hierarchy=None):
    if parcel_count < 1 or max_contributions < 1 or len(seeds) < 2 or len(set(seeds)) != len(seeds):
        raise ValueError("Require positive budgets and distinct ensemble seeds")
    if not bandwidths_m or len(set(bandwidths_m)) != len(bandwidths_m) or not all(0 < h <= 1 for h in bandwidths_m):
        raise ValueError("Require distinct bandwidths inside synthetic fluid box")
    if adaptive is not None and not 0 < adaptive[1] <= adaptive[2] <= 1:
        raise ValueError("Adaptive bandwidth bounds must fit the synthetic fluid box")
    modes = list(bandwidths_m) + ([None] if adaptive is not None else [])
    rows = []
    for seed in seeds:
        rng = Random(seed)
        parcels = [SimpleNamespace(position_m=tuple(rng.triangular(1, 3, 2) for _ in range(3)),
                   diameter_m=1e-6, multiplicity=1.) for _ in range(parcel_count)]
        widths = None
        preparation_seconds = 0.
        if adaptive is not None:
            start = perf_counter()
            k, lo, hi = adaptive
            widths = neighbor_bandwidths(parcels, neighbors=k, min_width_m=lo,
                                          max_width_m=hi, max_parcels=parcel_count)
            preparation_seconds = perf_counter()-start
        for spacing in (.5, .25, .125, .0625):
            grid = SimpleNamespace(origin_m=(0.,)*3, spacing_m=(spacing,)*3,
                                   shape=(round(4/spacing),)*3)
            for h in modes:
                start = perf_counter()
                bandwidth = (lambda p: (h,)*3) if h is not None else (
                    lambda p: widths[p.diameter_m, p.position_m])
                counts, contributions = reconstruct_counts(parcels, grid,
                    bandwidth=bandwidth, admit_support=lambda p, width: True,
                    max_parcels=parcel_count, max_contributions=max_contributions)
                elapsed = perf_counter()-start
                total = fsum(fsum(row.values()) for row in counts.values())
                row = dict(seed=seed, spacing_m=spacing, bandwidth_m=h,
                    bandwidth_preparation_seconds=preparation_seconds if h is None else 0.,
                    normalized_density_l1=density_error(counts, spacing, parcel_count),
                    relative_count_error=abs(total/parcel_count-1), occupied_cells=len(counts),
                    contributions=contributions, reconstruction_seconds=elapsed)
                if hierarchy is not None:
                    level, tolerance = hierarchy
                    start = perf_counter()
                    leaves, bound = adaptive_cells(counts, grid, max_level=level,
                        relative_volume_l1=tolerance, admit_cell=lambda level, cell: True)
                    row.update(hierarchy_seconds=perf_counter()-start,
                               hierarchy_leaves=len(leaves), hierarchy_l1_bound=bound,
                               hierarchy_relative_count_error=abs(fsum(
                                   fsum(v.values()) for v in leaves.values())/parcel_count-1))
                    reference_error,truth_error=hierarchy_errors(leaves,counts,grid,parcel_count)
                    row.update(hierarchy_measured_l1=reference_error,hierarchy_density_l1=truth_error)
                    if reference_error>bound+1e-12:
                        raise ArithmeticError("Posthoc hierarchy exceeded estimated L1 bound")
                    start=perf_counter()
                    direct,direct_bound,work=direct_hierarchy(parcels,grid,bandwidth=bandwidth,
                        admit_support=lambda p,width: True,admit_cell=lambda level,cell: True,
                        max_level=level,relative_volume_l1=tolerance,max_parcels=parcel_count,
                        max_contributions=max_contributions)
                    direct_seconds=perf_counter()-start
                    reference_error,truth_error=hierarchy_errors(direct,counts,grid,parcel_count)
                    if reference_error>direct_bound+1e-12:
                        raise ArithmeticError("Direct hierarchy exceeded estimated L1 bound")
                    row.update(direct_seconds=direct_seconds,direct_leaves=len(direct),
                        direct_contributions=work,direct_l1_bound=direct_bound,
                        direct_measured_l1=reference_error,direct_density_l1=truth_error,
                        direct_relative_count_error=abs(fsum(fsum(v.values())
                            for v in direct.values())/parcel_count-1))
                rows.append(row)
    summary = []
    for spacing in (.5, .25, .125, .0625):
        for h in modes:
            group = [row for row in rows if row['spacing_m']==spacing and row['bandwidth_m']==h]
            summary.append(dict(spacing_m=spacing, bandwidth_m=h,
                mean_density_l1=fsum(row['normalized_density_l1'] for row in group)/len(group),
                max_relative_count_error=max(row['relative_count_error'] for row in group),
                max_contributions=max(row['contributions'] for row in group),
                mean_reconstruction_seconds=fsum(row['reconstruction_seconds'] for row in group)/len(group)))
            if hierarchy is not None:
                summary[-1].update({f"mean_{key}":fsum(row[key] for row in group)/len(group)
                    for key in ("hierarchy_leaves","hierarchy_measured_l1","hierarchy_density_l1",
                                "hierarchy_seconds","direct_leaves","direct_measured_l1",
                                "direct_density_l1","direct_seconds","direct_contributions")})
    return dict(scope="Synthetic independent triangular ensembles in a fully fluid 4 m box; no native wall or optical qualification",
                parcels_per_ensemble=parcel_count, seeds=seeds,
                adaptive=adaptive, hierarchy=hierarchy, rows=rows, summary=summary)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parcels', type=int, required=True)
    p.add_argument('--seeds', type=int, nargs='+', required=True)
    p.add_argument('--bandwidths-m', type=float, nargs='+', required=True)
    p.add_argument('--max-contributions', type=int, required=True)
    p.add_argument('--neighbors', type=int)
    p.add_argument('--min-width-m', type=float)
    p.add_argument('--max-width-m', type=float)
    p.add_argument('--hierarchy-level', type=int)
    p.add_argument('--hierarchy-l1', type=float)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    adaptive = (a.neighbors, a.min_width_m, a.max_width_m)
    hierarchy = (a.hierarchy_level, a.hierarchy_l1)
    for group in (adaptive, hierarchy):
        if any(v is not None for v in group) and any(v is None for v in group):
            p.error("Supply all parameters of the selected adaptive/hierarchy option")
    report = run(parcel_count=a.parcels, seeds=a.seeds, bandwidths_m=a.bandwidths_m,
                 max_contributions=a.max_contributions,
                 adaptive=adaptive if a.neighbors is not None else None,
                 hierarchy=hierarchy if a.hierarchy_level is not None else None)
    with a.output.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)


if __name__ == '__main__':
    main()
