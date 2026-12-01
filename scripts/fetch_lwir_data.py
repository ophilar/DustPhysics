"""Acquire the original Di Biagio et al. (2017) longwave supplement.

Preserve archive and member provenance without guessing the data schema or
redistributing a transformed dataset. This gate verifies acquisition, not
optical constants, measurement independence, or scientific calibration.
"""
import argparse
import hashlib
import json
from pathlib import Path
from scripts.source_acquisition import fetch_source, inspect_archive

DOI = "10.5194/acp-17-1901-2017"
SOURCE = "https://acp.copernicus.org/articles/17/1901/2017/acp-17-1901-2017-supplement.zip"


def acquire(output, *, max_download_bytes, max_uncompressed_bytes):
    raw, resolved = fetch_source(SOURCE, allowed_hosts={"acp.copernicus.org"},
                                 max_download_bytes=max_download_bytes)
    members = inspect_archive(raw, max_uncompressed_bytes=max_uncompressed_bytes)
    report = {"doi": DOI, "requested_url": SOURCE, "resolved_url": resolved,
              "scope": "original publisher supplement; contents not yet interpreted",
              "archive_bytes": len(raw), "archive_sha256": hashlib.sha256(raw).hexdigest(),
              "members": members}
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    (output / "source.zip").write_bytes(raw)
    (output / "source.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report, indent=2, allow_nan=False))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--max-download-bytes", type=int, required=True)
    p.add_argument("--max-uncompressed-bytes", type=int, required=True)
    args = p.parse_args()
    acquire(args.output, max_download_bytes=args.max_download_bytes,
            max_uncompressed_bytes=args.max_uncompressed_bytes)
