"""Resolve the newest source archive advertised by the official DDSCAT downloads page."""
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import tarfile
from urllib.parse import urljoin, urlsplit
from urllib.request import urlopen, Request
import argparse

DOWNLOADS = "https://ddscat.wikidot.com/downloads"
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

def fetch(url):
    with urlopen(Request(url,headers={"User-Agent":"DustPhysics scientific verification"}),timeout=60) as response:
        if urlsplit(response.geturl()).hostname not in HOSTS or urlsplit(response.geturl()).scheme != "https":
            raise ValueError("Unexpected DDSCAT download host")
        return response.read()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    url = select_archive(fetch(DOWNLOADS).decode("utf-8"))
    data = fetch(url)
    archive = args.output/Path(urlsplit(url).path).name
    archive.write_bytes(data)
    (args.output/"source.json").write_text(json.dumps({"url":url,"sha256":hashlib.sha256(data).hexdigest()},indent=2))
    with tarfile.open(archive,"r:gz") as bundle:
        bundle.extractall(args.output/"source",filter="data")

if __name__ == "__main__":
    main()
