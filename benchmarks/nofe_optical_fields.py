"""Export independent native optical snapshots for the shared NOFE experiment.

Run from repository root: python -m benchmarks.nofe_optical_fields
  --train TRAIN.json --test TEST.json --points N --seed SEED --output dataset.json
Use the FluxCore research/nofe-al evaluator on dataset.json. No physical
coefficients, OpenFOAM artifacts, or Mitsuba production paths are modified.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from dustphysics.transport import load_spatial_report


def sample_report(path, points, rng):
    report = json.loads(path.read_text())
    wavelengths = sorted({row["wavelength_m"] for row in report["material"]})
    if not wavelengths:
        raise ValueError("No material spectrum")
    volumes = [load_spatial_report(report, w) for w in wavelengths]
    grid = volumes[0].grid
    n = int(np.prod(grid.shape))
    if not 4 <= points <= n:
        raise ValueError("Requested sample exceeds grid or contains fewer than four cells")
    indices = rng.choice(n, points, replace=False)
    zyx = np.column_stack(np.unravel_index(indices, tuple(reversed(grid.shape))))
    xyz = np.array(grid.origin_m) + (zyx[:, ::-1] + .5) * np.array(grid.spacing_m)
    values = np.column_stack([a[..., 0].reshape(-1)[indices] for v in volumes
                             for a in (v.extinction, v.albedo)])
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite optical field")
    return wavelengths, {"x": xyz.tolist(), "y": values.tolist()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--train", nargs="+", type=Path, required=True)
    p.add_argument("--test", nargs="+", type=Path, required=True)
    p.add_argument("--points", type=int, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    hashes = [hashlib.sha256(f.read_bytes()).hexdigest() for f in a.train+a.test]
    if len(set(hashes)) != len(hashes):
        p.error("Duplicate snapshot across or within splits")
    rng = np.random.default_rng(a.seed)
    rows = [sample_report(f, a.points, rng) for f in a.train+a.test]
    if any(w != rows[0][0] for w, _ in rows):
        p.error("Wavelength channels must agree across snapshots")
    dataset = {"causal": False, "train": [s for _, s in rows[:len(a.train)]],
               "test": [s for _, s in rows[len(a.train):]],
               "source_hashes": hashes, "wavelengths_m": rows[0][0],
               "channel_order": ["extinction_m_inv", "albedo"],
               "coordinate_units": "metres"}
    a.output.write_text(json.dumps(dataset, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
