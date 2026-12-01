"""Resolve published CESAM dataset DOI metadata without inventing file URLs."""
import argparse
import hashlib
import json
from pathlib import Path
from scripts.source_acquisition import fetch_source


def resolve(inventory, output):
    source = json.loads(Path(inventory).read_text())
    entries = source["datasets"]
    if len(entries) != 19 or len({e["doi"] for e in entries}) != 19:
        raise ValueError("Expected 19 unique published datasets")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    results = []
    for entry in entries:
        doi = entry["doi"]
        if not doi.startswith("10.25326/"):
            raise ValueError("Unexpected dataset DOI prefix")
        raw, resolved = fetch_source("https://api.datacite.org/dois/"+doi,
            allowed_hosts={"api.datacite.org"}, max_download_bytes=2000000)
        attributes = json.loads(raw)["data"]["attributes"]
        if attributes["doi"].lower() != doi.lower():
            raise ValueError("DOI metadata mismatch")
        (output/(doi.split("/")[1]+".json")).write_bytes(raw)
        results.append({**entry, "metadata_sha256": hashlib.sha256(raw).hexdigest(),
                        "metadata_url": resolved, "landing_url": attributes["url"],
                        "titles": attributes["titles"], "rights": attributes.get("rightsList", []),
                        "related_identifiers": attributes.get("relatedIdentifiers", [])})
    report = {"source": source, "scope": "DOI metadata only; no observed time series yet",
              "datasets": results}
    (output/"manifest.json").write_text(json.dumps(report, indent=2, ensure_ascii=False))
    print(json.dumps(results, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inventory", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    resolve(a.inventory, a.output)
