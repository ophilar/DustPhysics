"""Replay native OpenFOAM mass counters with explicit boundary/inventory semantics."""
import argparse
import hashlib
import json
import re
from pathlib import Path
from math import fsum
from dataclasses import asdict

from dustphysics.mass_history import MassState, audit_mass_history
from scripts.source_acquisition import read_bounded_file

NUMBER = r"[0-9.eE+-]+"
TIME = re.compile(r"^Time = ("+NUMBER+r")s\s*$")
MASS = re.compile(r"^\s*Current mass in system\s*=\s*("+NUMBER+r")\s*$")
INJECTION = re.compile(r"^\s*mass introduced\s*=\s*("+NUMBER+r")\s*$")
PATCH = re.compile(r"^\s*Parcel fate \(number, mass\)\s*:\s*patch (\S+)\s*$")
COUNT = re.compile(r"^\s*Current number of parcels\s*=\s*(\d+)\s*$")
FATE = re.compile(r"^\s*- (escape|stick)\s*=\s*(\d+),\s*("+NUMBER+r")\s*$")
PATCHES = {"walls", "lowerInlet", "upperInlet", "outlet"}


RETAINED_SCOPE = "vehicle retained-stick inventory, rounded native log counters"


def read_retained_audit(path, *, native_log_sha256):
    """Read and authenticate the exact bytes of a passed retained-stick audit."""
    raw = read_bounded_file(path, max_bytes=16*1024**2)
    audit = json.loads(raw)
    if (not isinstance(audit,dict) or audit.get("passed") is not True
            or audit.get("scope") != RETAINED_SCOPE
            or audit.get("source_sha256") != native_log_sha256):
        raise ValueError("Require passed mass audit for this exact native log")
    return audit, hashlib.sha256(raw).hexdigest()


def parse_history(text, *, allow_inlet_escape=False, vehicle_source_count=None, include_counts=False):
    """Require complete per-step reports and reject unsupported loss channels."""
    vehicle = vehicle_source_count is not None
    if vehicle and (type(vehicle_source_count) is not int or vehicle_source_count<=0 or allow_inlet_escape):
        raise ValueError("Require explicit positive vehicle source count and vehicle boundary policy")
    time = None
    record = None
    patch = None
    states = []
    previous = None
    previous_patches = None
    total_count = None
    fate_counts = {}
    inventory_counts = []

    def close():
        nonlocal record, previous, previous_patches
        if record is None:
            return
        introduced, fates, suspended = record
        if any(set(v)!={"escape","stick"} for v in fates.values()):
            raise ValueError("Incomplete native patch fate counters")
        if vehicle:
            # Native momentumCloud massInSystem includes retained stuck parcels.
            # LocalInteraction keeps stuck parcels, disables moving, removes escapes.
            expected_open={"inlet","freestream"}
            solid=set(fates)-expected_open
            if len(introduced)!=vehicle_source_count or not expected_open<=set(fates) or "ground" not in solid or not solid<= {"ground","wall","body","frontWheels","rearWheels"}:
                raise ValueError("Incomplete or unsupported vehicle cloud counters")
            if any(fates[name]["stick"]!=0 for name in expected_open) or any(fates[name]["escape"]!=0 for name in solid):
                raise ValueError("Vehicle patch fate violates configured boundary policy")
            exhaust_patches=tuple(sorted(expected_open))
            deposited=fsum(fates[name]["stick"] for name in solid)
            airborne=fsum((suspended,-deposited))
            if airborne<0:
                raise ValueError("Deposited inventory exceeds total native mass")
        else:
            if len(introduced)!=2 or set(fates)!=PATCHES:
                raise ValueError("Incomplete or unsupported native cloud counters")
            if any(v["stick"]!=0 for v in fates.values()):
                raise ValueError("Nonzero stuck inventory requires verified fate semantics")
            exhaust_patches = ("lowerInlet","upperInlet","outlet") if allow_inlet_escape else ("outlet",)
            if any(v["escape"]!=0 for name,v in fates.items() if name not in exhaust_patches):
                raise ValueError("Unexpected non-outlet escape in reference case")
            deposited=0.
            airborne=suspended
        counters = (*introduced, *(fates[name][kind] for name in sorted(fates) for kind in ("escape","stick")))
        if previous is not None and (set(fates)!=previous_patches or any(a<b for a,b in zip(counters,previous))):
            raise ValueError("Native cumulative counter decreased")
        if states and time<=states[-1].time_s:
            raise ValueError("Native time is not strictly increasing")
        states.append(MassState(time,airborne,fsum(introduced),deposited,fsum(fates[name]["escape"] for name in exhaust_patches),0.))
        if include_counts:
            if total_count is None:
                raise ValueError("Missing native parcel count")
            deposited_count = sum(v["stick"] for v in fate_counts.values())
            if deposited_count>total_count:
                raise ValueError("Deposited parcel count exceeds total")
            inventory_counts.append({"time_s":time,"total":total_count,
                                     "airborne":total_count-deposited_count,
                                     "deposited":deposited_count})
        previous = counters
        previous_patches=set(fates)
        record = None

    for line in text.splitlines():
        match = TIME.fullmatch(line)
        if match:
            close()
            time = float(match[1])
            patch = None
            total_count = None
            fate_counts = {}
            continue
        match = COUNT.fullmatch(line)
        if match:
            if total_count is not None:
                raise ValueError("Duplicate native parcel count")
            total_count = int(match[1])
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
            fate_counts[patch] = {}
            continue
        match = FATE.fullmatch(line)
        if match:
            if patch is None or match[1] in fates[patch]:
                raise ValueError("Unexpected or duplicate fate report")
            fate_counts[patch][match[1]] = int(match[2])
            fates[patch][match[1]] = float(match[3])
    close()
    if len(states)<2 or states[0].time_s<=0:
        raise ValueError("Expected nonempty positive-time native history")
    # This unchanged upstream case starts with empty cloud; verify initial
    # report against its own injection/escape counters through the same gate.
    states = (MassState(0.,0.,0.,0.,0.,0.),*states)
    if include_counts:
        return states, [{"time_s":0.,"total":0,"airborne":0,"deposited":0},*inventory_counts]
    return states


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--absolute-kg",type=float,required=True)
    p.add_argument("--relative",type=float,required=True)
    p.add_argument("--allow-inlet-escape",action="store_true")
    p.add_argument("--vehicle-source",type=Path,help="Explicit vehicle replay source JSON")
    a=p.parse_args(argv)
    raw=a.source.read_bytes()
    vehicle_count=None if a.vehicle_source is None else len(json.loads(a.vehicle_source.read_text())["sources"])
    result=parse_history(raw.decode(), allow_inlet_escape=a.allow_inlet_escape,
                         vehicle_source_count=vehicle_count,include_counts=vehicle_count is not None)
    states, counts = result if vehicle_count is not None else (result,None)
    report=audit_mass_history(states,absolute_kg=a.absolute_kg,relative=a.relative)
    report.update(scope=(RETAINED_SCOPE if vehicle_count is not None else "mineral-pulse injectionChannel, rounded native log counters" if a.allow_inlet_escape
                         else "unchanged upstream injectionChannel, rounded native log counters"),
                  source_sha256=hashlib.sha256(raw).hexdigest(),
                  absolute_kg=a.absolute_kg,relative=a.relative,
                  states=[asdict(s) for s in states])
    if counts is not None:
        report["parcel_counts"] = counts
    with a.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in report.items() if k not in ("states","rows","parcel_counts")},indent=2))
    raise SystemExit(0 if report["passed"] else 1)


if __name__=="__main__":
    main()
