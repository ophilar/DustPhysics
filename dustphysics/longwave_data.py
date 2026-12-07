"""Di Biagio et al. (2017) effective aerosol indices from original tables.

Exact published spectral nodes; retain both reported standard deviations.
No interpolation, extrapolation, probabilistic interpretation or mixing of
source samples. Nominal indices use the existing MaterialSample contract.
"""
from dataclasses import dataclass
from decimal import Decimal
from math import isfinite
from zipfile import ZipFile
from hashlib import sha256
from io import BytesIO
from .coupling import MaterialSample

HEADER = ("wavelength(microns)", "real_part(n)", "imaginary_part(k)",
          "standard_deviation(n)", "standard_deviation(k)")
SOURCES = ("Niger", "Libya", "Taklimakan", "Kuwait", "Bodele", "Ethiopia",
           "Arizona", "Morocco", "Tunisia", "Atacama", "Mali", "Namib-2",
           "Gobi", "Australia", "Algeria", "Namib-1", "Patagonia",
           "SaudiArabia", "Mauritania")
GRID = tuple(Decimal("3.00") + i * Decimal("0.02") for i in range(601))


@dataclass(frozen=True)
class DustIndexRow:
    material: MaterialSample
    sigma_n: float
    sigma_k: float


def parse_table(raw):
    lines = raw.decode("utf-8-sig").splitlines()
    if not lines or tuple(lines[0].split("\t")) != HEADER:
        raise ValueError("Unexpected published longwave header")
    data = [line.split() for line in lines[1:] if line.strip()]
    if len(data) != len(GRID):
        raise ValueError("Incomplete published wavelength grid")
    rows = []
    for expected, values in zip(GRID, data):
        if len(values) != 5 or Decimal(values[0]) != expected:
            raise ValueError("Unexpected wavelength or column count")
        n, k, sn, sk = map(float, values[1:])
        if not all(isfinite(v) and v >= 0 for v in (sn, sk)):
            raise ValueError("Invalid reported standard deviations")
        rows.append(DustIndexRow(MaterialSample(float(expected * Decimal("0.000001")), n, k),
                                 sn, sk))
    return tuple(rows)


def read_original_tables(path, *, max_uncompressed_bytes, max_archive_bytes=20_000_000):
    from scripts.source_acquisition import inspect_archive, read_bounded_file
    raw = read_bounded_file(path, max_bytes=max_archive_bytes)
    members = inspect_archive(raw, max_uncompressed_bytes=max_uncompressed_bytes)
    expected = {f"Supplementary/CRI_results_{source}.txt": source for source in SOURCES}
    actual = {member["name"] for member in members
              if member["name"].startswith("Supplementary/CRI_results_")}
    if actual != set(expected):
        raise ValueError("Unexpected published source inventory")
    with ZipFile(BytesIO(raw)) as archive:
        tables = {source: parse_table(archive.read(name)) for name, source in expected.items()}
    return {"archive_sha256": sha256(raw).hexdigest(),
            "members": members}, tables
