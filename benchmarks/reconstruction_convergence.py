"""Independent synthetic density benchmark; not a native plume qualification."""
import argparse
import json
from math import fsum, prod
from pathlib import Path
from random import Random
from time import perf_counter
from types import SimpleNamespace

from dustphysics.reconstruction import reconstruct_counts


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


def run(*, parcel_count, seeds, bandwidths_m, max_contributions):
    if parcel_count < 1 or max_contributions < 1 or len(seeds) < 2 or len(set(seeds)) != len(seeds):
        raise ValueError("Require positive budgets and distinct ensemble seeds")
    if not bandwidths_m or len(set(bandwidths_m)) != len(bandwidths_m) or not all(0 < h <= 1 for h in bandwidths_m):
        raise ValueError("Require distinct bandwidths inside synthetic fluid box")
    rows = []
    for seed in seeds:
        rng = Random(seed)
        parcels = [SimpleNamespace(position_m=tuple(rng.triangular(1, 3, 2) for _ in range(3)),
                   diameter_m=1e-6, multiplicity=1.) for _ in range(parcel_count)]
        for spacing in (.5, .25, .125, .0625):
            grid = SimpleNamespace(origin_m=(0.,)*3, spacing_m=(spacing,)*3,
                                   shape=(round(4/spacing),)*3)
            for h in bandwidths_m:
                start = perf_counter()
                counts, contributions = reconstruct_counts(parcels, grid,
                    bandwidth=lambda p: (h,)*3, admit_support=lambda p, width: True,
                    max_parcels=parcel_count, max_contributions=max_contributions)
                elapsed = perf_counter()-start
                total = fsum(fsum(row.values()) for row in counts.values())
                rows.append(dict(seed=seed, spacing_m=spacing, bandwidth_m=h,
                    normalized_density_l1=density_error(counts, spacing, parcel_count),
                    relative_count_error=abs(total/parcel_count-1), occupied_cells=len(counts),
                    contributions=contributions, reconstruction_seconds=elapsed))
    summary = []
    for spacing in (.5, .25, .125, .0625):
        for h in bandwidths_m:
            group = [row for row in rows if row['spacing_m']==spacing and row['bandwidth_m']==h]
            summary.append(dict(spacing_m=spacing, bandwidth_m=h,
                mean_density_l1=fsum(row['normalized_density_l1'] for row in group)/len(group),
                max_relative_count_error=max(row['relative_count_error'] for row in group),
                max_contributions=max(row['contributions'] for row in group),
                mean_reconstruction_seconds=fsum(row['reconstruction_seconds'] for row in group)/len(group)))
    return dict(scope="Synthetic independent triangular ensembles in a fully fluid 4 m box; no native wall or optical qualification",
                parcels_per_ensemble=parcel_count, seeds=seeds, rows=rows, summary=summary)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parcels', type=int, required=True)
    p.add_argument('--seeds', type=int, nargs='+', required=True)
    p.add_argument('--bandwidths-m', type=float, nargs='+', required=True)
    p.add_argument('--max-contributions', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    report = run(parcel_count=a.parcels, seeds=a.seeds, bandwidths_m=a.bandwidths_m,
                 max_contributions=a.max_contributions)
    with a.output.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)


if __name__ == '__main__':
    main()
