"""Independent conservation audit for time-dependent nonreactive dust transport.

Solver adapters supply cumulative, mutually exclusive boundary mass transfers.
The audit does not compute particle motion, infer sources from concentrations,
or treat numerical residual as a physical loss. All quantities are SI.
"""
from dataclasses import dataclass, asdict
from math import isfinite
from fractions import Fraction
import argparse
import json
from pathlib import Path
import hashlib


@dataclass(frozen=True)
class MassState:
    time_s: float
    suspended_kg: float
    injected_kg: float
    deposited_kg: float
    exhausted_kg: float
    sampled_kg: float

    def __post_init__(self):
        if not all(isfinite(value) and value >= 0 for value in asdict(self).values()):
            raise ValueError("Require finite nonnegative time and mass")


_TRANSFER_FIELDS = ("injected_kg", "deposited_kg", "exhausted_kg", "sampled_kg")


def audit_mass_history(states, *, absolute_kg, relative):
    """Check both interval and global balance, with explicit error budgets.

    The first state defines the initial inventory and cumulative-counter
    baseline. Deposited mass is net irreversible removal in this contract;
    resuspension must be recorded as an explicit new source. Transfers must
    not overlap. The tolerance scales with interval/cumulative throughput and
    the starting inventory, never with an arbitrarily chosen unit mass.
    """
    states = tuple(states)
    if len(states) < 2:
        raise ValueError("At least two distinct times required")
    if not all(isfinite(v) and v >= 0 for v in (absolute_kg, relative)) or absolute_kg+relative == 0:
        raise ValueError("Specify a nonzero finite mass tolerance")
    if any(not isinstance(s, MassState) for s in states):
        raise TypeError("Require explicit MassState records")
    first = states[0]
    rows = []
    def residual(start, end):
        # Audit the exact values represented by the native export, not a
        # sequence of rounded counter differences. This does not certify
        # the upstream physical integration or export accuracy.
        incoming=Fraction(end.injected_kg)-Fraction(start.injected_kg)
        losses=[Fraction(getattr(end,k))-Fraction(getattr(start,k)) for k in _TRANSFER_FIELDS[1:]]
        error=Fraction(end.suspended_kg)-Fraction(start.suspended_kg)-incoming+sum(losses)
        scale=Fraction(start.suspended_kg)+incoming
        budget=Fraction(absolute_kg)+Fraction(relative)*scale
        return {"residual_kg":float(error),"budget_kg":float(budget),"passed":abs(error)<=budget}
    for previous, current in zip(states, states[1:]):
        if current.time_s <= previous.time_s:
            raise ValueError("Times must be strictly increasing")
        if any(getattr(current,k)<getattr(previous,k) for k in _TRANSFER_FIELDS):
            raise ValueError("Cumulative mass counter decreased")
        rows.append({"time_s": current.time_s,
                     "interval": residual(previous,current),
                     "global": residual(first,current)})
    return {"passed": all(row[k]["passed"] for row in rows for k in ("interval","global")),
            "initial_state": asdict(first), "rows": rows,
            "max_interval_residual_kg": max(abs(r["interval"]["residual_kg"]) for r in rows),
            "max_global_residual_kg": max(abs(r["global"]["residual_kg"]) for r in rows)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--absolute-kg", type=float, required=True)
    p.add_argument("--relative", type=float, required=True)
    a = p.parse_args()
    raw = a.source.read_bytes()
    states = [MassState(**row) for row in json.loads(raw)]
    report = audit_mass_history(states, absolute_kg=a.absolute_kg, relative=a.relative)
    report.update(source_sha256=hashlib.sha256(raw).hexdigest(),
                  absolute_kg=a.absolute_kg, relative=a.relative)
    with a.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
    print(json.dumps(report, indent=2))
    raise SystemExit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()
