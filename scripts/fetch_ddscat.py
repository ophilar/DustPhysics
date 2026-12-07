"""Fetch the reviewed DDSCAT source archive and verify its digest before extraction."""
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import tarfile
from urllib.parse import urljoin, urlsplit
from scripts.source_acquisition import fetch_source
from pathlib import PurePosixPath
import argparse

DOWNLOADS = "https://ddscat.wikidot.com/downloads"
# Source provenance from the successful native cross-check, run 46485440030.
REVIEWED_ARCHIVE = "https://ddscat.wikidot.com/local--files/downloads/ddscat7.3.4_250505.tgz"
REVIEWED_SHA256 = "ccbb03bc3002f5b6c53c10c187a938f68c910361c6fbe6c3786195c1f5d164b5"
SOURCE = re.compile(r"ddscat(\d+(?:\.\d+)+)_(\d{6,8})\.(?:tgz|tar\.gz)$",re.I)
HOSTS = {"ddscat.wikidot.com","ddscat.wdfiles.com","www.ddscat.org","ddscat.org"}

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            href = dict(attrs).get("href")
            if href:
                self.links.append(href)

def select_archive(html, base=DOWNLOADS):
    parser = Links()
    parser.feed(html)
    candidates = {}
    for href in parser.links:
        url = urljoin(base,href)
        parts = urlsplit(url)
        match = SOURCE.fullmatch(Path(parts.path).name)
        if not match or parts.hostname not in HOSTS:
            continue
        if parts.scheme not in {"http","https"}:
            continue
        url = parts._replace(scheme="https",fragment="").geturl()
        key = (tuple(map(int,match[1].split("."))),int(match[2]))
        candidates.setdefault(key,set()).add(url)
    if not candidates:
        raise ValueError("No official DDSCAT source archive found on downloads page")
    latest = candidates[max(candidates)]
    if len(latest) != 1:
        raise ValueError(f"Ambiguous newest source archive: {sorted(latest)}")
    return latest.pop()

def fetch(url, *, max_bytes):
    return fetch_source(url, allowed_hosts=HOSTS, max_download_bytes=max_bytes)[0]

def verify_source(data):
    if hashlib.sha256(data).hexdigest() != REVIEWED_SHA256:
        raise ValueError("DDSCAT source SHA256 mismatch")

def extract_source(archive, destination, *, max_bytes, max_members):
    # Reject special files and links; only ordinary source files/directories are needed.
    with tarfile.open(archive, "r:gz") as bundle:
        total = 0
        members = []
        names = set()
        for entry in bundle:
            name = PurePosixPath(entry.name)
            if (name.is_absolute() or ".." in name.parts or "\\" in entry.name
                    or not (entry.isfile() or entry.isdir()) or name in names):
                raise ValueError("Unsafe or duplicate DDSCAT archive member")
            names.add(name)
            total += entry.size
            members.append(entry)
            if total > max_bytes or len(members) > max_members:
                raise ValueError("DDSCAT archive budget exceeded")
        bundle.extractall(destination, members=members, filter="data")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--max-download-bytes",type=int,default=100*1024**2)
    p.add_argument("--max-uncompressed-bytes",type=int,default=512*1024**2)
    p.add_argument("--max-members",type=int,default=10000)
    args = p.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    if min(args.max_download_bytes,args.max_uncompressed_bytes,args.max_members) <= 0:
        p.error("Budgets must be positive")
    url = REVIEWED_ARCHIVE
    data = fetch(url,max_bytes=args.max_download_bytes)
    verify_source(data)
    archive = args.output/Path(urlsplit(url).path).name
    archive.write_bytes(data)
    (args.output/"source.json").write_text(json.dumps({"url":url,"sha256":hashlib.sha256(data).hexdigest()},indent=2))
    extract_source(archive,args.output/"source",max_bytes=args.max_uncompressed_bytes,max_members=args.max_members)

if __name__ == "__main__":
    main()
