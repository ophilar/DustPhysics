"""Run upstream dda-bench on unmodified ADDA and DDSCAT for one sphere.

This checks a shared physical sphere, not bitwise agreement of matched DDA
discretizations. dda-bench owns the external solver execution and extraction.
"""
import argparse
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path
import hashlib
import json
import math
import shutil
import subprocess

from dustphysics.scattering import SphereCase, Efficiencies, mie_sphere, discrepancy

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def read_efficiencies(path):
    rows = json.loads(path.read_text())["engines"]
    if set(rows) != {"adda", "ddscat"}:
        raise ValueError("Expected complete ADDA and DDSCAT results")
    result = {}
    for engine, row in rows.items():
        extinction, absorption = float(row["Qext"]), float(row["Qabs"])
        result[engine] = Efficiencies(extinction, absorption, extinction-absorption)
    return result

def run_crosscheck(adda, ddscat, output, grid, atol, rtol, timeout):
    # One shared sphere and material from upstream dda-bench's supplied
    # dielectric table. Positive imaginary index follows DDSCAT convention.
    case = SphereCase(0.1e-6,0.5e-6,1.302265942870714,0.07678923076154483)
    reference = mie_sphere(case)
    discrepancy(reference, reference, atol, rtol)
    if type(grid) is not int or grid < 3 or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("Require a grid >= 3 and positive finite timeout")
    binaries = {}
    for name, executable in (("adda",adda),("ddscat",ddscat),("dda-bench","dda-bench"),("ddscatcli","ddscatcli")):
        found = shutil.which(str(executable))
        if found is None:
            raise FileNotFoundError(executable)
        binaries[name] = str(Path(found).resolve())
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    subprocess.run([binaries["dda-bench"],"--init"], cwd=output, check=True, timeout=timeout)
    config_path = output/"dda_codes.json"
    config = json.loads(config_path.read_text())
    config = {name: config[name] for name in ("adda","ddscat")}
    config["adda"]["exe"] = binaries["adda"]
    config["ddscat"]["exe"] = binaries["ddscatcli"]
    config["ddscat"]["prefix"] = "ddscatcli"
    config["ddscat"]["env"]["DDSCAT_EXE"] = binaries["ddscat"]
    # Stock solvers can have different discretization/iteration conventions.
    # The upstream matching-digit metadata is diagnostic, not our acceptance.
    config_path.write_text(json.dumps(config, indent=2))
    dielectric = "diel/m1.302265942870714_0.07678923076154483"
    if not (output/"bin"/dielectric).is_file():
        raise FileNotFoundError(dielectric)
    commands = "\n".join([
        "# @case: sphere",
        "# @tol: 0 16",
        "# @tol_res: 0 16",
        f"adda -shape sphere -grid {grid} -eq_rad 0.1 -lambda 0.5 -m {case.n} {case.k} -eps 8",
        f'ddscatcli -CMDSOL QMRCCG -CALPHA LATTDR -MEM_ALLOW "{grid} {grid} {grid}" -CSHAPE ELLIPSOID -SHPAR "{grid} {grid} {grid}" -DIEL {dielectric} -WAVELENGTHS "0.5 0.5 1 \'LIN\'" -AEFF "0.1 0.1 1 \'LIN\'" -TOL 1e-8 -IORTH 2 -POL_E01 "(0,0) (1,0) (0,0)" -ROT_BETA "0 0 1" -ROT_THETA "0 0 1" -ROT_PHI "0 0 1" -CMDTRQ NOTORQ -NRFLD 0 -run',
        "",
    ])
    (output/"DDA_commands").write_text(commands)
    report = {"case":asdict(case),"grid":grid,"atol":atol,"rtol":rtol,
              "versions":{name:version(name) for name in ("dda-bench","ddscatcli","miepython")},
              "binaries":{name:{"path":path,"sha256":digest(Path(path))} for name,path in binaries.items()},
              "input_hashes":{str(path.relative_to(output)):digest(path) for path in
                 (config_path,output/"DDA_commands",output/"bin/ddscat.par",output/"bin"/dielectric)},
              "mie":asdict(reference),"accepted":False}
    report_path = output/"comparison.json"
    report_path.write_text(json.dumps(report,indent=2,allow_nan=False))
    with (output/"benchmark.log").open("w") as log:
        subprocess.run([binaries["dda-bench"],"--output",str(output/"results")],
                       cwd=output, stdout=log, stderr=subprocess.STDOUT,
                       check=True,timeout=timeout)
    results = read_efficiencies(output/"results/sphere/results.json")
    report["engines"] = {}
    for name, value in results.items():
        errors, accepted = discrepancy(value,reference,atol,rtol)
        report["engines"][name] = {"efficiencies":asdict(value),"absolute_errors":errors,"accepted":accepted}
    report["accepted"] = all(row["accepted"] for row in report["engines"].values())
    report_path.write_text(json.dumps(report,indent=2,allow_nan=False))
    return report

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("adda","ddscat","output"):
        parser.add_argument("--"+name,required=True)
    parser.add_argument("--grid",type=int,required=True)
    for name in ("atol","rtol","timeout"):
        parser.add_argument("--"+name,type=float,required=True)
    args = parser.parse_args()
    return 0 if run_crosscheck(**vars(args))["accepted"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
