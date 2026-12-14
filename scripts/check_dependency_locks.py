"""Reject drift between direct dependency manifests and platform-specific wheel locks."""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
PIN = re.compile(r"([A-Za-z0-9_.-]+)==([^\s]+)((?: --hash=sha256:[a-f0-9]{64})*)")

def pins(path, *, locked, seen=None):
    seen = set() if seen is None else seen
    path = path.resolve()
    if path in seen:
        raise ValueError(f"Repeated dependency include: {path}")
    seen.add(path)
    result = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("-r "):
            nested = pins(path.parent / line[3:], locked=locked, seen=seen)
        else:
            match = PIN.fullmatch(line)
            if match is None or bool(match[3]) != locked:
                raise ValueError(f"Invalid dependency entry in {path}: {line}")
            nested = {re.sub(r"[-_.]+", "-", match[1]).lower(): match[2]}
        if result.keys() & nested.keys():
            raise ValueError(f"Duplicate dependency in {path}")
        result.update(nested)
    return result

def check():
    profiles = {
        "base": "requirements.txt",
        "test": "requirements-test.txt",
        "dda": "requirements-dda.txt",
        "transport": "requirements-transport.txt",
        "eradiate": "requirements-eradiate.txt",
        "rerun": "requirements-rerun.txt",
        "eradiate-build": "requirements-eradiate-build.txt",
        "carla": "requirements-carla.txt",
        "catalog": "requirements-catalog.txt",
        "audit-3.14": "requirements-audit.txt",
        "audit-3.12": "requirements-audit.txt",
    }
    for profile, manifest in profiles.items():
        direct = pins(ROOT / manifest, locked=False)
        resolved = pins(ROOT / "locks" / f"{profile}.txt", locked=True)
        drift = {name: (version, resolved.get(name)) for name, version in direct.items()
                 if resolved.get(name) != version}
        if drift:
            raise ValueError(f"Lock drift in {profile}: {drift}")
    print(f"All {len(profiles)} dependency locks agree with direct requirements.")

if __name__ == "__main__":
    check()
