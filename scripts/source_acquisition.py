"""Bounded acquisition and provenance of published scientific inputs."""
import hashlib
import io
from pathlib import PurePosixPath
from urllib.parse import urlsplit
from urllib.request import Request, HTTPRedirectHandler, build_opener
from time import monotonic
from zipfile import ZipFile


def fetch_source(url, *, allowed_hosts, max_download_bytes):
    if type(max_download_bytes) is not int or max_download_bytes <= 0:
        raise ValueError("Require positive download budget")
    def validate(value):
        parsed = urlsplit(value)
        if (parsed.scheme != "https" or parsed.hostname not in allowed_hosts
                or parsed.username is not None or parsed.password is not None
                or parsed.port not in (None, 443)):
            raise ValueError("Unexpected scientific source endpoint")
    class RestrictedRedirect(HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            validate(newurl)
            return super().redirect_request(req, fp, code, msg, headers, newurl)
    validate(url)
    with build_opener(RestrictedRedirect()).open(Request(url, headers={"User-Agent": "DustPhysics scientific verification"}),
                 timeout=60) as response:
        resolved = response.geturl()
        validate(resolved)
        deadline = monotonic() + 60
        chunks = bytearray()
        while True:
            if monotonic() > deadline:
                raise TimeoutError("Scientific download deadline exceeded")
            block = response.read1(min(65536, max_download_bytes + 1 - len(chunks)))
            if not block:
                break
            chunks.extend(block)
            if len(chunks) > max_download_bytes:
                raise ValueError("Download budget exceeded")
        raw = bytes(chunks)
    if len(raw) > max_download_bytes:
        raise ValueError("Download budget exceeded")
    return raw, resolved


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
