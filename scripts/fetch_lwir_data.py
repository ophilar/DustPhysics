"""Acquire the original Di Biagio et al. (2017) longwave supplement.

Preserve archive and member provenance without guessing the data schema or
redistributing a transformed dataset. This gate verifies acquisition, not
optical constants, measurement independence, or scientific calibration.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit
from urllib.request import Request, urlopen
from zipfile import ZipFile

DOI = "10.5194/acp-17-1901-2017"
SOURCE = "https://acp.copernicus.org/articles/17/1901/2017/acp-17-1901-2017-supplement.zip"


def inspect_archive(raw, *, max_uncompressed_bytes):
    if type(max_uncompressed_bytes) is not int or max_uncompressed_bytes <= 0:
        raise ValueError("Require positive archive budget")
    with ZipFile(io.BytesIO(raw)) as archive:
        files = [entry for entry in archive.infolist() if not entry.is_dir()]
        names = [entry.filename for entry in files]
        if not files or len(names) != len(set(names)):
            raise ValueError("Require nonempty archive with unique member names")
        if sum(entry.file_size for entry in files) > max_uncompressed_bytes:
            raise ValueError("Uncompressed archive budget exceeded")
        members = []
        for entry in files:
            name = PurePosixPath(entry.filename)
            if name.is_absolute() or ".." in name.parts or "\\" in entry.filename:
                raise ValueError("Unsafe archive member path")
            data = archive.read(entry)  # zip CRC checked by stdlib
            members.append({"name": entry.filename, "bytes": len(data),
                            "sha256": hashlib.sha256(data).hexdigest()})
    return members


def acquire(output, *, max_download_bytes, max_uncompressed_bytes):
    if type(max_download_bytes) is not int or max_download_bytes <= 0:
        raise ValueError("Require positive download budget")
    with urlopen(Request(SOURCE, headers={"User-Agent": "DustPhysics scientific verification"}),
                 timeout=60) as response:
        resolved = response.geturl()
        if urlsplit(resolved).scheme != "https" or urlsplit(resolved).hostname != "acp.copernicus.org":
            raise ValueError("Unexpected publisher download endpoint")
        raw = response.read(max_download_bytes + 1)
    if len(raw) > max_download_bytes:
        raise ValueError("Download budget exceeded")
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
