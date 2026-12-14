"""Independent synthetic density benchmark; not a native plume qualification."""
import argparse
import json
from math import fsum, prod
from pathlib import Path
from random import Random
from time import perf_counter
from types import SimpleNamespace

from dustphysics.reconstruction import adaptive_cells, neighbor_bandwidths, reconstruct_counts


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
