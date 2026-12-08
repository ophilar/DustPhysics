"""Bounded Arb admission experiment against the retained rational collision oracle.

This is an independent reference experiment, not a production solver.
"""
from importlib.metadata import version
from pathlib import Path
import json
import platform
import runpy
from statistics import median
from time import perf_counter

from flint import ctx
from dustphysics.certified_arithmetic import ball
from dustphysics.certified_particles import collision_enclosure
from dustphysics.particles import Gas,Sphere


def evaluate(nominal,bits):
    gas=Gas(nominal["T"],nominal["mu"],nominal["rho_g"],nominal["ell"])
    first=Sphere(nominal["d1"],nominal["rho"])
    second=Sphere(nominal["d2"],nominal["rho"])
    _,kb,kg=collision_enclosure(first,second,gas,nominal["g"],target_bits=1,
                                initial_bits=bits,max_bits=bits)
    with ctx.workprec(bits):
        return {"KB":kb,"KG":kg,"ratio":kg/kb}


def main():
    witness = Path(__file__).resolve().parents[1] / "reference" / "rational_collision_enclosure.py"
    start = perf_counter()
    nominal = runpy.run_path(str(witness))
    witness_seconds = perf_counter() - start
    # Predeclared experiment target, not a production tolerance.
    target_bits, max_bits = 80, 256
    trials = []
    for bits in (32, 64, 128, 256):
        timings = []
        for _ in range(7):
            start = perf_counter()
            results = evaluate(nominal, bits)
            timings.append(perf_counter() - start)
        with ctx.workprec(max_bits):
            accuracy = {name: value.rel_accuracy_bits() for name, value in results.items()}
            for name, value in results.items():
                lower, upper = nominal[name]
                if not value.is_finite() or not value.overlaps(ball(lower).union(ball(upper))):
                    raise ArithmeticError(f"Arb disagrees with rational witness: {name}")
            trials.append({"working_bits": bits, "accuracy_bits": accuracy,
                           "median_evaluation_seconds": median(timings)})
            if min(accuracy.values()) >= target_bits:
                report = {"python_flint": version("python-flint"), "python": platform.python_version(),
                          "platform": platform.platform(), "target_bits": target_bits,
                          "max_bits": max_bits, "trials": trials,
                          "enclosures": {name: str(value) for name, value in results.items()},
                          "rational_witness_load_and_evaluation_seconds": witness_seconds,
                          "scope": "Exact nominal decimal inputs; arithmetic enclosure only.",
                          "timing_note": "Witness time includes loading and its fixed series precision; not a matched-accuracy speedup."}
                print(json.dumps(report, indent=2))
                return
    raise ArithmeticError("Arb precision budget exhausted")


if __name__ == "__main__":
    main()
