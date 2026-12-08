"""Bounded acquisition and provenance of published scientific inputs."""
import hashlib
import io
from pathlib import PurePosixPath, Path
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


def checked_input_file(path, *, max_bytes=None):
    """Validate an ordinary input before native or streaming consumption."""
    path=Path(path)
    if not path.is_file() or path.is_symlink():
        raise ValueError("Expected ordinary input file")
    if max_bytes is not None:
        if type(max_bytes) is not int or max_bytes<=0:
            raise ValueError("Require positive file budget")
        if path.stat().st_size>max_bytes:
            raise ValueError("Local file budget exceeded")
    return path


def read_bounded_file(path, *, max_bytes):
    """Read only ordinary local files and enforce the limit before parsing."""
    if type(max_bytes) is not int or max_bytes <= 0:
        raise ValueError("Require positive file budget")
    path=checked_input_file(path,max_bytes=max_bytes)
    with path.open("rb") as stream:
        raw = stream.read(max_bytes + 1)
    if len(raw) > max_bytes:
        raise ValueError("Local file budget exceeded")
    return raw


def inspect_archive(raw, *, max_uncompressed_bytes, max_members=10000):
    """Inspect an in-memory publisher archive or a bounded local ZIP stream."""
    return inspect_zip(io.BytesIO(raw),max_uncompressed_bytes=max_uncompressed_bytes,
                       max_members=max_members)


def inspect_archive_file(path, *, max_archive_bytes, max_uncompressed_bytes, max_members=10000):
    return inspect_zip(checked_input_file(path,max_bytes=max_archive_bytes),
                       max_uncompressed_bytes=max_uncompressed_bytes,max_members=max_members)


def inspect_zip(source, *, max_uncompressed_bytes, max_members):
    if type(max_uncompressed_bytes) is not int or max_uncompressed_bytes <= 0:
        raise ValueError("Require positive archive budget")
    with ZipFile(source) as archive:
        entries = archive.infolist()
        if type(max_members) is not int or not 0 < len(entries) <= max_members:
            raise ValueError("Archive member budget exceeded")
        files = [entry for entry in entries if not entry.is_dir()]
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
            digest = hashlib.sha256()
            count = 0
            with archive.open(entry) as stream:
                while block := stream.read(65536):
                    count += len(block)
                    if count > entry.file_size:
                        raise ValueError("Archive member exceeds declared size")
                    digest.update(block)
            if count != entry.file_size:
                raise ValueError("Archive member size mismatch")
            members.append({"name": entry.filename, "bytes": count,
                            "sha256": digest.hexdigest()})
    return members


def sha256_file(path):
    """Hash a regular scientific input incrementally, without retaining it."""
    with checked_input_file(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()
