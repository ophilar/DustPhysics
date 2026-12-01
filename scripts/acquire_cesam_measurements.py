"""Acquire the exact unrestricted original files listed by ACTRIS DVAS.

This adapter consumes verified discovery evidence, not guessed file URLs.
Catalog HTTP links are explicitly tested via HTTPS on the same host; no
insecure downgrade, authentication bypass or implicit schema inference.
"""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import urlsplit
from uuid import UUID
from scripts.source_acquisition import fetch_source

HOST="eurochamp.ipsl.upmc.fr"
MAX_BYTES=2_000_000


def distribution_plan(report, *, expected_doi):
    if report["identity"]["doi"].casefold()!=expected_doi.casefold():
        raise ValueError("Discovery identity mismatch")
    documents=report["documents"]
    if len(documents)!=1:
        raise ValueError("Require exactly one authoritative catalog record")
    item=documents[0]
    record=item["record"]
    digest=hashlib.sha256(json.dumps(record,sort_keys=True,ensure_ascii=False,
                                   allow_nan=False).encode()).hexdigest()
    if digest!=item["sha256"]:
        raise ValueError("Catalog record hash mismatch")
    if record["identification"]["identifier"]["pid"].casefold()!=("https://doi.org/"+expected_doi).casefold():
        raise ValueError("Catalog DOI mismatch")
    if record["dataset_metadata"]["repository"]["repository_id"]!="ASC" or record["facility"]["name"]!="CESAM":
        raise ValueError("Unexpected repository or facility")
    usage=record["usage_information"]
    if usage["data_licence"]!="CC-BY-4.0":
        raise ValueError("Require verified open data license")
    uid=str(UUID(urlsplit(report["identity"]["landing_url"]).fragment.removeprefix("/datasets/")))
    plans=[]
    names=set()
    for entry in record["distribution_information"]:
        if entry["access_restriction"]["restricted"] is not False:
            raise ValueError("Restricted data; explicit access required")
        parsed=urlsplit(entry["dataset_url"])
        parts=parsed.path.split("/")
        if (parsed.scheme not in ("http","https") or parsed.netloc!=HOST
                or parsed.query or parsed.fragment or len(parts)!=5
                or parts[:4]!=["","datacenter-rest","data",uid]):
            raise ValueError("Unexpected catalog distribution endpoint")
        name=parts[-1]
        if not name or not all(c.isascii() and (c.isalnum() or c in "._-") for c in name) or name in names:
            raise ValueError("Unexpected or duplicate source filename")
        fmt=entry["data_format"]
        if fmt not in ("EDF","PDF") or not name.lower().endswith("."+fmt.lower()):
            raise ValueError("Unexpected format")
        size=entry["transfersize"]["size"]
        if entry["transfersize"]["unit"]!="B" or type(size) not in (int,float) or not 0<size<=MAX_BYTES or int(size)!=size:
            raise ValueError("Invalid catalog byte count")
        names.add(name)
        plans.append({"name":name,"format":fmt,"catalog_url":entry["dataset_url"],
                      "https_url":parsed._replace(scheme="https").geturl(),
                      "expected_bytes":int(size)})
    if len(plans)!=3 or sorted(p["format"] for p in plans)!=["EDF","EDF","PDF"]:
        raise ValueError("Unexpected published Niger file inventory")
    return plans,usage,digest


def acquire(report, output, *, expected_doi):
    plans,usage,digest=distribution_plan(report,expected_doi=expected_doi)
    output=Path(output)
    output.mkdir(parents=True,exist_ok=False)
    results=[]
    for plan in plans:
        row=dict(plan)
        try:
            data,resolved=fetch_source(plan["https_url"],allowed_hosts={HOST},
                                       max_download_bytes=MAX_BYTES)
            row.update(resolved_url=resolved,actual_bytes=len(data),
                       sha256=hashlib.sha256(data).hexdigest())
            if len(data)!=plan["expected_bytes"]:
                raise ValueError("Catalog byte count mismatch")
            if plan["format"]=="PDF":
                if not data.startswith(b"%PDF-"):
                    raise ValueError("Expected original PDF")
            elif b"\0" in data or data.lstrip().lower().startswith((b"<html",b"<!doctype",b"<?xml")):
                raise ValueError("Expected plain-text EDF, not HTML/XML/binary")
            (output/plan["name"]).write_bytes(data)
            row["verified"]=True
        except (OSError,ValueError) as error:
            # Preserve independent per-file evidence, but fail the whole
            # acquisition if any original is absent or inconsistent.
            row.update(verified=False,error=f"{type(error).__name__}: {error}")
        results.append(row)
    result={"doi":expected_doi,"catalog_sha256":digest,"usage":usage,
            "files":results,"passed":all(row["verified"] for row in results),
            "scope":"original byte acquisition only; EDF schema and physical units unverified"}
    (output/"manifest.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
    print(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--discovery",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--doi",required=True)
    a=p.parse_args()
    result=acquire(json.loads(a.discovery.read_text()),a.output,expected_doi=a.doi)
    raise SystemExit(0 if result["passed"] else 1)
