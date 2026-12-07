"""Export independent native optical snapshots and pulse-replay reports for the shared NOFE experiment.

Run from repository root: python -m benchmarks.nofe_optical_fields
  --train TRAIN.json --test TEST.json --points N --seed SEED --output dataset.json
Use the FluxCore research/nofe-al evaluator on dataset.json. No physical
coefficients, OpenFOAM artifacts, or Mitsuba production paths are modified.
"""
import argparse
import hashlib
import json
from math import prod
from pathlib import Path

import numpy as np

from dustphysics.transport import load_spatial_report, MAX_OPTICAL_VOLUME_BYTES
from dustphysics.coupling import UniformGrid
from scripts.source_acquisition import read_bounded_file

# Bound serialized inputs and retained Python sample values independently.
MAX_REPORT_BYTES = 128 * 1024**2
MAX_DATASET_VALUES = 2_000_000


def sample_snapshot(report, points, rng, *, remaining_values=MAX_DATASET_VALUES, max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES):
    wavelengths = sorted({row["wavelength_m"] for row in report["material"]})
    if not wavelengths:
        raise ValueError("No material spectrum")
    grid = UniformGrid(**report["grid"])
    n = prod(grid.shape)
    if type(points) is not int or not 4 <= points <= n:
        raise ValueError("Requested sample exceeds grid or contains fewer than four cells")
    if points*(4+2*len(wavelengths)) > remaining_values:
        raise ValueError("NOFE retained sample budget exceeded")
    if n*8 > max_volume_bytes:
        raise ValueError("Dense optical volume budget exceeded")
    indices = rng.choice(n, points, replace=False)
    zyx = np.column_stack(np.unravel_index(indices, tuple(reversed(grid.shape))))
    xyz = np.array(grid.origin_m) + (zyx[:, ::-1] + .5) * np.array(grid.spacing_m)
    # Keep only one dense wavelength volume live; retain sampled cells only.
    values = np.empty((points, 2*len(wavelengths)), dtype=np.float32)
    for i, wavelength in enumerate(wavelengths):
        v = load_spatial_report(report, wavelength,max_volume_bytes=max_volume_bytes)
        values[:, 2*i] = v.extinction[..., 0].reshape(-1)[indices]
        values[:, 2*i+1] = v.albedo[..., 0].reshape(-1)[indices]
        del v
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite optical field")
    return wavelengths, {"x": xyz.tolist(), "y": values.tolist(),
                         "cell_volume_m3": float(grid.cell_volume_m3),
                         "total_grid_cells": n, "sampled_cell_indices": indices.tolist()}


def load_report(path, points, rng, *, remaining_values=MAX_DATASET_VALUES,
                max_report_bytes=MAX_REPORT_BYTES, max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES):
    raw = read_bounded_file(path, max_bytes=max_report_bytes)
    source_hash = hashlib.sha256(raw).hexdigest()
    report = json.loads(raw)
    if report.get("native_volume_queries_verified") is not True:
        raise ValueError("Require a verified native optical report")
    revision = report.get("openfoam_revision")
    if not isinstance(revision, str) or not revision:
        raise ValueError("Require native OpenFOAM revision")
    # Group all time slices of one native replay in the same split.
    snapshots = report.get("snapshots", [report])
    if not snapshots:
        raise ValueError("Empty native snapshot collection")
    run_identity = report.get("mass_history_sha256", report.get("cloud_sha256"))
    if not isinstance(run_identity, str) or len(run_identity) != 64:
        raise ValueError("Missing immutable native run identity")
    required = len(snapshots)*points*(4+2*len({row['wavelength_m'] for row in report['material']}))
    if required > remaining_values:
        raise ValueError("NOFE retained sample budget exceeded")
    rows = []
    for snapshot in snapshots:
        cloud = snapshot.get("cloud_sha256")
        if not isinstance(cloud, str) or len(cloud) != 64:
            raise ValueError("Missing immutable native cloud identity")
        waves, field = sample_snapshot({**report, "cells": snapshot["cells"]}, points, rng, remaining_values=remaining_values,max_volume_bytes=max_volume_bytes)
        field.update({"cloud_sha256": cloud, "run_identity": run_identity,
                      "openfoam_revision": revision, "time_s": snapshot.get("time_s"),
                      "source_sha256": source_hash})
        rows.append((waves, field))
    return rows


def build_dataset(train, test, points, seed, *, max_report_bytes=MAX_REPORT_BYTES,
                  max_dataset_values=MAX_DATASET_VALUES, max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES):
    if any(type(v) is not int or v <= 0 for v in (max_report_bytes,max_dataset_values,max_volume_bytes)):
        raise ValueError("Require positive integer NOFE resource limits")
    rng = np.random.default_rng(seed)
    remaining = max_dataset_values
    splits = []
    for group in (train, test):
        split = []
        for path in group:
            loaded = load_report(path, points, rng, remaining_values=remaining,max_report_bytes=max_report_bytes,
                                 max_volume_bytes=max_volume_bytes)
            remaining -= sum(points*(4+2*len(waves)) for waves, _ in loaded)
            split.extend(loaded)
        splits.append(split)
    rows = splits[0] + splits[1]
    if not all(splits):
        raise ValueError("Require independent training and test runs")
    clouds = [field["cloud_sha256"] for _, field in rows]
    if len(clouds) != len(set(clouds)):
        raise ValueError("Duplicate native snapshot")
    run_ids = [{field["run_identity"] for _, field in group} for group in splits]
    if run_ids[0] & run_ids[1]:
        raise ValueError("Native replay leakage between splits")
    if any(w != rows[0][0] for w, _ in rows):
        raise ValueError("Wavelength channels must agree across snapshots")
    return {"causal": False, "train": [s for _, s in splits[0]],
            "test": [s for _, s in splits[1]], "wavelengths_m": rows[0][0],
            "channel_order": ["extinction_m_inv", "albedo"],
            "coordinate_units": "metres"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--train", nargs="+", type=Path, required=True)
    p.add_argument("--test", nargs="+", type=Path, required=True)
    p.add_argument("--points", type=int, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--max-report-bytes",type=int,default=MAX_REPORT_BYTES)
    p.add_argument("--max-dataset-values",type=int,default=MAX_DATASET_VALUES)
    p.add_argument("--max-volume-bytes",type=int,default=MAX_OPTICAL_VOLUME_BYTES)
    a = p.parse_args()
    dataset = build_dataset(a.train, a.test, a.points, a.seed,max_report_bytes=a.max_report_bytes,
                            max_dataset_values=a.max_dataset_values,max_volume_bytes=a.max_volume_bytes)
    with a.output.open("x") as stream:
        json.dump(dataset, stream, allow_nan=False)


if __name__ == "__main__":
    main()
