"""Tie the active native Eradiate installation to an independently reviewed wheel."""
import argparse
from hashlib import sha256
from importlib.metadata import distribution
import json
from pathlib import Path, PurePosixPath
import re
from zipfile import ZipFile
from scripts.source_acquisition import sha256_file


def verify_wheel(wheel, expected_sha256):
    if not re.fullmatch(r"[a-f0-9]{64}",expected_sha256):
        raise ValueError("Require reviewed wheel SHA-256")
    if sha256_file(wheel)!=expected_sha256:
        raise ValueError("Reviewed wheel hash mismatch")
    dist=distribution("eradiate-mitsuba")
    from importlib.util import find_spec
    site=Path(dist.locate_file("")).resolve()
    package=site/"mitsuba"
    spec=find_spec("mitsuba")
    if spec is None or spec.origin is None or Path(spec.origin).resolve().parent!=package:
        raise ValueError("Imported Mitsuba differs from installed distribution")
    checked={}
    with ZipFile(wheel) as archive:
        entries=[i for i in archive.infolist() if not i.is_dir() and
                 not PurePosixPath(i.filename).parts[0].endswith((".dist-info",".data"))]
        if not any(i.filename.startswith("mitsuba/") for i in entries) or len({i.filename for i in entries})!=len(entries):
            raise ValueError("Missing or duplicate native package files")
        for entry in entries:
            name=PurePosixPath(entry.filename)
            if name.is_absolute() or ".." in name.parts or "\\" in entry.filename:
                raise ValueError("Unexpected package member path")
            path=Path(dist.locate_file(entry.filename))
            if not path.resolve().is_relative_to(site):
                raise ValueError("Native file escapes package")
            if not path.is_file() or path.is_symlink() or path.stat().st_size!=entry.file_size:
                raise ValueError(f"Installed native file differs: {entry.filename}")
            with archive.open(entry) as stream:
                from hashlib import file_digest
                digest=file_digest(stream,"sha256").hexdigest()
            if sha256_file(path)!=digest:
                raise ValueError(f"Installed native hash differs: {entry.filename}")
            checked[entry.filename]=digest
    # Reject additional native plugins/binaries that could shadow the wheel.
    roots={PurePosixPath(name).parts[0] for name in checked}
    actual=set()
    for root in roots:
        path=site/root
        files=path.rglob("*") if path.is_dir() else (path,)
        actual.update(p.relative_to(site).as_posix() for p in files
                      if p.is_file() and "__pycache__" not in p.parts and p.suffix!=".pyc")
    if actual!=set(checked):
        raise ValueError("Installed package inventory differs from reviewed wheel")
    return {"wheel":Path(wheel).name,"wheel_sha256":expected_sha256,
            "version":dist.version,"package_files_verified":len(checked),
            "package_tree_sha256":sha256(json.dumps(checked,sort_keys=True).encode()).hexdigest()}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheel",type=Path)
    parser.add_argument("sha256")
    args=parser.parse_args()
    print(json.dumps(verify_wheel(args.wheel,args.sha256),indent=2))


if __name__=="__main__":
    main()
