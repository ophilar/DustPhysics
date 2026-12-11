"""Resolve the published Niger CESAM experiment in the official ACTRIS DVAS catalog.

Use previously verified DataCite identity evidence. This step discovers
distribution metadata, not measurement values. Never synthesize file paths.
"""
import argparse
import hashlib
import json
from importlib.metadata import version
from itertools import islice
from pathlib import Path
from urllib.parse import urlsplit
from uuid import UUID

PROD_API = "https://prod-actris-md.nilu.no"
PID_FIELD = "identification.identifier.pid.keyword"


def catalog_search(pid):
    """Yield DVAS metadata documents without the vulnerable dvas client."""
    import httpx

    search_after = None
    while True:
        query = {
            "query": {"bool": {"must": [{"term": {PID_FIELD: pid}}]}},
            "size": 10,
            "sort": [{PID_FIELD: {"order": "asc"}}],
        }
        if search_after is not None:
            query["search_after"] = search_after
        with httpx.Client(timeout=30.0) as client:
            response = client.post(f"{PROD_API}/api/metadata/search",
                                   json={"search": query})
        response.raise_for_status()
        result = response.json()
        hits = result.get("response", {}).get("hits", {}).get("hits", [])
        for hit in hits:
            yield hit["_source"]
        total = result.get("response", {}).get("hits", {}).get("total", {}).get("value", 0)
        if total <= len(hits) or not hits:
            return
        search_after = hits[-1]["sort"]


def verified_identity(inventory, metadata, sample):
    source=json.loads(Path(inventory).read_text())
    entries=[e for e in source["datasets"] if e["sample"]==sample]
    if len(entries)!=1:
        raise ValueError("Sample must identify one published dataset")
    doi=entries[0]["doi"]
    metadata=Path(metadata)
    manifest=json.loads((metadata/"manifest.json").read_text())
    if manifest["source"]!=source:
        raise ValueError("DataCite inventory does not match published inventory")
    entries=[e for e in manifest["datasets"] if e["sample"]==sample and e["doi"]==doi]
    if len(entries)!=1:
        raise ValueError("Missing or duplicate DataCite record")
    raw=(metadata/(doi.split("/")[1]+".json")).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=entries[0]["metadata_sha256"]:
        raise ValueError("DataCite evidence hash mismatch")
    attr=json.loads(raw)["data"]["attributes"]
    landing=attr["url"]
    if attr["doi"].casefold()!=doi.casefold() or landing!=entries[0]["landing_url"]:
        raise ValueError("DataCite identity mismatch")
    url=urlsplit(landing)
    if (url.scheme!="https" or url.hostname!="data.eurochamp.org"
            or not url.fragment.startswith("/datasets/")):
        raise ValueError("Unexpected published chamber landing-page identity")
    uid=str(UUID(url.fragment.removeprefix("/datasets/")))
    # Search only identifiers actually obtained from the DOI and landing page,
    # not approximate sample names. Include the DOI's canonical URL form.
    identifiers=tuple(dict.fromkeys((doi,doi.lower(),"https://doi.org/"+doi,
                                      "https://doi.org/"+doi.lower(),uid,landing)))
    return {"sample":sample,"doi":doi,"landing_url":landing,
            "metadata_sha256":entries[0]["metadata_sha256"],
            "identifiers":identifiers}


def string_values(value):
    if isinstance(value,str):
        yield value
    elif isinstance(value,dict):
        for item in value.values():
            yield from string_values(item)
    elif isinstance(value,list):
        for item in value:
            yield from string_values(item)


def discover(identity, query, *, max_per_identifier=3):
    if type(max_per_identifier) is not int or max_per_identifier<1:
        raise ValueError("Positive record budget required")
    matched={}
    attempts=[]
    identifiers={x.casefold() for x in identity["identifiers"]}
    for pid in identity["identifiers"]:
        docs=list(islice(query(pid),max_per_identifier+1))
        if len(docs)>max_per_identifier:
            raise ValueError("Exact-identity search exceeds record budget")
        hits=[]
        for doc in docs:
            # The official client exposes document JSON. Preserve it, rather
            # than guessing the distribution/file schema.
            if not isinstance(doc,dict):
                raise TypeError("Unexpected DVAS document representation")
            raw=json.dumps(doc,sort_keys=True,ensure_ascii=False,allow_nan=False).encode()
            digest=hashlib.sha256(raw).hexdigest()
            exact=bool(identifiers.intersection(x.casefold() for x in string_values(doc)))
            hits.append({"sha256":digest,"identity_matched":exact})
            if exact:
                matched[digest]=doc
        attempts.append({"queried_pid":pid,"hits":hits})
    return {"identity":identity,"attempts":attempts,
            "documents":[{"sha256":key,"record":value} for key,value in matched.items()]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inventory",type=Path,required=True)
    p.add_argument("--metadata",type=Path,required=True)
    p.add_argument("--sample",required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    identity=verified_identity(args.inventory,args.metadata,args.sample)
    report=discover(identity,catalog_search)
    report.update(scope="exact-identity discovery; raw measurement retrieval pending",
                  package_version=version("httpx"),
                  metadata_license="CC-BY-4.0; source ACTRIS DVAS")
    with args.output.open("x") as f:
        json.dump(report,f,indent=2,ensure_ascii=False,allow_nan=False)
    print(json.dumps({"sample":args.sample,"package_version":report["package_version"],
                      "attempts":report["attempts"],"matching_records":len(report["documents"])},
                     indent=2))
    if not report["documents"]:
        raise SystemExit("No exact-identity metadata record; no download URL inferred")


if __name__=="__main__":
    main()
