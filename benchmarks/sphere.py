"""Run: python -m benchmarks.sphere --help"""
import argparse
from pathlib import Path
from dustphysics.scattering import SphereCase, benchmark

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("radius-m", "wavelength-m", "n", "k", "atol", "rtol", "residual-exponent", "timeout-seconds"):
        parser.add_argument("--"+name, required=True, type=float)
    parser.add_argument("--grids", required=True, nargs="+", type=int)
    parser.add_argument("--adda", required=True)
    parser.add_argument("--output", required=True, type=Path)
    a = parser.parse_args()
    report = benchmark(SphereCase(a.radius_m,a.wavelength_m,a.n,a.k), a.grids,
                       a.residual_exponent,a.adda,a.output,a.timeout_seconds,a.atol,a.rtol)
    print(a.output/"comparison.json")
    return 0 if report["accepted"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
