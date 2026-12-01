"""Acquire CESAM facility CAD provenance or the 2023 experiment supplement."""
import argparse
import hashlib
import json
from pathlib import Path
from scripts.source_acquisition import fetch_source, inspect_archive

SOURCES = {
    "supplement": ("https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41598-023-39336-7/MediaObjects/41598_2023_39336_MOESM1_ESM.pdf", "media.springernature.com"),
    "cad": ("https://www.eurochamp.org/Portals/55/Chambers/CESAM-detailled%20information/CESAM-CADdescription_by_EPanguiba33.zip?ver=2017-11-30-115943-650", "www.eurochamp.org"),
}


def acquire(kind, output, *, max_download_bytes, max_uncompressed_bytes):
    url, host = SOURCES[kind]
    raw, resolved = fetch_source(url, allowed_hosts={host},
                                 max_download_bytes=max_download_bytes)
    report = {"kind": kind, "requested_url": url, "resolved_url": resolved,
              "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    if kind == "cad":
        report["members"] = inspect_archive(raw, max_uncompressed_bytes=max_uncompressed_bytes)
        if not any(row["name"].lower().endswith((".stp", ".step")) for row in report["members"]):
            raise ValueError("Facility archive contains no STEP model")
        # Record provenance only; the facility does not specify a redistribution
        # license on the source page. Future meshing can fetch the source again.
    elif not raw.startswith(b"%PDF-"):
        raise ValueError("Expected publisher PDF supplement")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    if kind == "supplement":
        (output / "supplement.pdf").write_bytes(raw)
    (output / "source.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report, indent=2, allow_nan=False))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kind", choices=tuple(SOURCES), required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--max-download-bytes", type=int, required=True)
    p.add_argument("--max-uncompressed-bytes", type=int, required=True)
    args = p.parse_args()
    acquire(args.kind, args.output, max_download_bytes=args.max_download_bytes,
            max_uncompressed_bytes=args.max_uncompressed_bytes)
