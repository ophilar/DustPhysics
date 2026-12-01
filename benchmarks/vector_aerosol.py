"""Independent aerosol benchmark for a native vector transport executable.

RTSOS is a research-only external comparator (CC BY-NC 4.0), not a core
dependency. Compare the unmodified upstream Kokhanovsky aerosol case to
its bundled SCIATRAN reference, using the upstream comparison convention.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from math import cos, radians
import numpy as np


def reflected_rows(path):
    detector = None
    rows = {}
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if fields[:1] == ["DETECTOR"]:
            detector = int(fields[1])
        if detector != 1 or len(fields) != 6:
            continue
        try:
            values = np.array([float(s.replace("D","E")) for s in fields])
        except ValueError:
            continue
        key = tuple(round(x, 4) for x in values[:2])
        if key in rows:
            raise ValueError(f"Duplicate native direction {key}")
        rows[key] = values[2:]
    return rows


def compare(case, result, *, intensity_rtol, intensity_atol, dolp_atol):
    reference_path = case / "Kok_data/SCIATRAN_BENCHMARK_RESULTS/aerosol_refl_N_240.dat"
    reference = np.loadtxt(reference_path)
    if reference.shape != (90, 13) or not np.array_equal(reference[:,0], np.arange(90)):
        raise ValueError("Unexpected published reflection grid")
    rows = reflected_rows(result)
    output = []
    for row in reference:
        for j, phi in enumerate((0,90,180)):
            direction = (row[0], phi)
            native = rows[direction] / cos(radians(60))
            ref = row[1+4*j:5+4*j]
            if not np.all(np.isfinite(native)) or not np.all(np.isfinite(ref)):
                raise ValueError("Nonfinite radiance")
            if any(s[0]<=0 or np.linalg.norm(s[1:])>s[0]*(1+1e-5) for s in (ref,native)):
                raise ValueError("Nonphysical reflected Stokes state")
            # Upstream radplot_Kok.m changes Q and V signs. DoLP is
            # invariant under these sign changes; no sensor basis is assumed.
            p_ref, p_native = (float(np.hypot(s[1],s[2])/s[0]) for s in (ref,native))
            error_i = abs(native[0]-ref[0])
            error_p = abs(p_native-p_ref)
            output.append({"theta_deg": row[0], "phi_deg": phi,
                           "reference_stokes": ref.tolist(), "native_stokes": native.tolist(),
                           "reference_dolp": p_ref, "native_dolp": p_native,
                           "reference_ideal_max_rejection": (1+p_ref)/2,
                           "native_ideal_max_rejection": (1+p_native)/2,
                           "intensity_abs_error": error_i, "dolp_abs_error": error_p,
                           "passed": bool(error_i <= intensity_atol+intensity_rtol*abs(ref[0])
                                          and error_p <= dolp_atol)})
    return {"scope": "Kokhanovsky spherical aerosol reflection, tau=0.3262; not dense mineral dust",
            "reference_sha256": hashlib.sha256(reference_path.read_bytes()).hexdigest(),
            "thresholds": {"intensity_rtol": intensity_rtol, "intensity_atol": intensity_atol,
                           "dolp_atol": dolp_atol},
            "max_dolp_error": max(r["dolp_abs_error"] for r in output),
            "peak_reference_dolp": max(r["reference_dolp"] for r in output),
            "peak_native_dolp": max(r["native_dolp"] for r in output),
            "passed": all(r["passed"] for r in output), "directions": output}


def run(args):
    case, executable, evidence = (Path(p).resolve() for p in (args.case,args.executable,args.output))
    evidence.mkdir()
    output = evidence / "native.txt"
    # Fortran filenames are bounded; use a short case-relative output name.
    result = case / "dustphysics_native.txt"
    if result.exists():
        raise FileExistsError(result)
    with (evidence / "solver.log").open("x") as log:
        subprocess.run([str(executable),"sosi.dat",result.name],cwd=case,stdout=log,
                       stderr=subprocess.STDOUT,timeout=args.timeout_s,check=True)
    output.write_bytes(result.read_bytes())
    report = compare(case, output, intensity_rtol=args.intensity_rtol,
                     intensity_atol=args.intensity_atol, dolp_atol=args.dolp_atol)
    report["executable_sha256"] = hashlib.sha256(executable.read_bytes()).hexdigest()
    report["inputs_sha256"] = {name:hashlib.sha256((case/name).read_bytes()).hexdigest()
                               for name in ("sosi.dat","sosi.amu","lognormalAA0p3BB0p8464.pmtx")}
    (evidence/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in report.items() if k!="directions"},allow_nan=False))
    if not report["passed"]:
        raise ArithmeticError("Native vector transport benchmark outside declared budgets")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("case","executable","output"):
        p.add_argument("--"+name,required=True)
    for name in ("intensity-rtol","intensity-atol","dolp-atol","timeout-s"):
        p.add_argument("--"+name,type=float,required=True)
    run(p.parse_args())
