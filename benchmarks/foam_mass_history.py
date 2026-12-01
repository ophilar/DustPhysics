"""Replay native injectionChannel mass counters, without rebuilding OpenFOAM.

This adapter deliberately covers the recorded upstream two-injector/four-patch
case, whose stick mass is zero throughout. A different cloud or a case retaining
stuck parcels in suspended inventory requires an explicitly verified adapter.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path
from math import fsum
from dataclasses import asdict

from dustphysics.mass_history import MassState, audit_mass_history

NUMBER = r"[0-9.eE+-]+"
TIME = re.compile(r"^Time = ("+NUMBER+r")s\s*$")
MASS = re.compile(r"^\s*Current mass in system\s*=\s*("+NUMBER+r")\s*$")
INJECTION = re.compile(r"^\s*mass introduced\s*=\s*("+NUMBER+r")\s*$")
PATCH = re.compile(r"^\s*Parcel fate \(number, mass\)\s*:\s*patch (\S+)\s*$")
FATE = re.compile(r"^\s*- (escape|stick)\s*=\s*\d+,\s*("+NUMBER+r")\s*$")
PATCHES = {"walls", "lowerInlet", "upperInlet", "outlet"}


def parse_history(text, *, allow_inlet_escape=False):
    """Require complete per-step reports and reject unsupported loss channels."""
    time = None
    record = None
    patch = None
    states = []
    previous = None

    def close():
        nonlocal record, previous
        if record is None:
            return
        introduced, fates, suspended = record
        if len(introduced)!=2 or set(fates)!=PATCHES or any(
                set(v)!={"escape","stick"} for v in fates.values()):
            raise ValueError("Incomplete or unsupported native cloud counters")
        if any(v["stick"]!=0 for v in fates.values()):
            raise ValueError("Nonzero stuck inventory requires verified fate semantics")
        exhaust_patches = ("lowerInlet","upperInlet","outlet") if allow_inlet_escape else ("outlet",)
        if any(v["escape"]!=0 for name,v in fates.items() if name not in exhaust_patches):
            raise ValueError("Unexpected non-outlet escape in reference case")
        counters = (*introduced, *(fates[name]["escape"] for name in exhaust_patches))
        if previous is not None and any(a<b for a,b in zip(counters,previous)):
            raise ValueError("Native cumulative counter decreased")
        if states and time<=states[-1].time_s:
            raise ValueError("Native time is not strictly increasing")
        states.append(MassState(time,suspended,fsum(introduced),0.,fsum(counters[2:]),0.))
        previous = counters
        record = None

    for line in text.splitlines():
        match = TIME.fullmatch(line)
        if match:
            close()
            time = float(match[1])
            patch = None
            continue
        match = MASS.fullmatch(line)
        if match:
            if time is None or record is not None:
                raise ValueError("Missing time or duplicate cloud mass report")
            record = ([],{},float(match[1]))
            continue
        if record is None:
            continue
        introduced,fates,_ = record
        match = INJECTION.fullmatch(line)
        if match:
            introduced.append(float(match[1]))
            continue
        match = PATCH.fullmatch(line)
        if match:
            patch = match[1]
            if patch in fates:
                raise ValueError("Duplicate patch report")
            fates[patch] = {}
            continue
        match = FATE.fullmatch(line)
        if match:
            if patch is None or match[1] in fates[patch]:
                raise ValueError("Unexpected or duplicate fate report")
            fates[patch][match[1]] = float(match[2])
    close()
    if len(states)<2 or states[0].time_s<=0:
        raise ValueError("Expected nonempty positive-time native history")
    # This unchanged upstream case starts with empty cloud; verify initial
    # report against its own injection/escape counters through the same gate.
    return (MassState(0.,0.,0.,0.,0.,0.),*states)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--absolute-kg",type=float,required=True)
    p.add_argument("--relative",type=float,required=True)
    p.add_argument("--allow-inlet-escape",action="store_true")
    a=p.parse_args()
    raw=a.source.read_bytes()
    states=parse_history(raw.decode(), allow_inlet_escape=a.allow_inlet_escape)
    report=audit_mass_history(states,absolute_kg=a.absolute_kg,relative=a.relative)
    report.update(scope=("mineral-pulse injectionChannel, rounded native log counters" if a.allow_inlet_escape
                         else "unchanged upstream injectionChannel, rounded native log counters"),
                  source_sha256=hashlib.sha256(raw).hexdigest(),
                  absolute_kg=a.absolute_kg,relative=a.relative,
                  states=[asdict(s) for s in states])
    with a.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in report.items() if k not in ("states","rows")},indent=2))
    raise SystemExit(0 if report["passed"] else 1)


if __name__=="__main__":
    main()
