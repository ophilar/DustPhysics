"""Acquire the publisher's Table 4 workbook for independent reconciliation."""
import argparse
import hashlib
import json
from pathlib import Path
from scripts.source_acquisition import fetch_source, inspect_archive, read_bounded_file

def acquire(inventory, output):
    data = json.loads(read_bounded_file(inventory, max_bytes=1024**2))
    url = data["publisher_table"]
    raw, resolved = fetch_source(url, allowed_hosts={"acp.copernicus.org"},
                                 max_download_bytes=5*1024**2)
    members = inspect_archive(raw, max_uncompressed_bytes=20*1024**2)
    names = {row["name"] for row in members}
    if not {"[Content_Types].xml", "xl/workbook.xml"} <= names:
        raise ValueError("Expected publisher XLSX workbook")
    report = {"doi": data["doi"], "requested_url": url, "resolved_url": resolved,
              "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw),
              "members": members, "scope": "publisher acquisition only; semantic reconciliation pending"}
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    (output/"table4.xlsx").write_bytes(raw)
    (output/"source.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report, indent=2, allow_nan=False))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    acquire(args.inventory, args.output)
