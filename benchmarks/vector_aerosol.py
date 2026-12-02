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


def reflected_rows(path, detector_id=1):
    detector = None
    rows = {}
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if fields[:1] == ["DETECTOR"]:
            detector = int(fields[1])
        if detector != detector_id or len(fields) != 6:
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



def depth_sweep(args):
    """Vary only optical depth and native numerical controls of the reference.

    No mineral-specific material, thermal source, or calibrated camera.
    The black surface and unpolarized collimated illumination are unchanged.
    """
    import re
    import shutil
    case, executable, evidence = (Path(p).resolve() for p in (args.case,args.executable,args.output))
    evidence.mkdir()
    template = (case/"sosi.dat").read_text()
    report = {"scope":"Kokhanovsky reference aerosol, nonthermal, optical-depth sensitivity; not mineral dust",
              "executable_sha256":hashlib.sha256(executable.read_bytes()).hexdigest(),
              "phase_matrix_sha256":hashlib.sha256((case/"lognormalAA0p3BB0p8464.pmtx").read_bytes()).hexdigest(),
              "thresholds":{"intensity_rtol":args.intensity_rtol,"intensity_atol":args.intensity_atol,
                            "dolp_atol":args.dolp_atol},
              "resolution_levels":[list(level) for level in args.levels],
              "cases":[]}
    for tau in args.depths:
        levels=[]
        for order, quadrature, legendre in args.levels:
            directory=evidence/f"tau-{tau:g}-orders-{order}"
            directory.mkdir()
            config, count = re.subn(r"(?m)^(1\s+)0\.3262(\s+1\.0\s+)", 
                                    lambda m:m[1]+str(tau)+m[2],template)
            if count!=1:
                raise ValueError("Unexpected original aerosol depth entry")
            config, count = re.subn(r"(?m)^40\s+200\s+220(\s+)", 
                                    lambda m:f"{order} {quadrature} 220"+m[1],config)
            if count!=1:
                raise ValueError("Unexpected original native quadrature controls")
            config, count = re.subn(r"(?m)^1\s+200\s+60(\s+)",
                                    lambda m:f"1 {legendre} 60"+m[1],config)
            if count!=1:
                raise ValueError("Unexpected original native phase expansion controls")
            (directory/"sosi.dat").write_text(config)
            for name in ("sosi.amu","lognormalAA0p3BB0p8464.pmtx","auxiliary_directory"):
                shutil.copyfile(case/name,directory/name)
            with (directory/"solver.log").open("x") as log:
                subprocess.run([str(executable),"sosi.dat","native.txt"],cwd=directory,
                               stdout=log,stderr=subprocess.STDOUT,timeout=args.timeout_s,check=True)
            states={}
            for detector, hemisphere in ((1,"reflection"),(2,"transmission")):
                for (theta,phi), state in reflected_rows(directory/"native.txt", detector).items():
                    # Omit the collimated direct-beam direction and grazing boundary.
                    if (detector==1 and 0<=theta<90) or (detector==2 and 90<theta<=180 and theta!=120):
                        s=state/cos(radians(60))
                        if not np.all(np.isfinite(s)) or s[0]<=0 or np.linalg.norm(s[1:])>s[0]*(1+1e-5):
                            raise ValueError(f"Nonphysical Stokes at tau={tau}, {hemisphere}, {theta}, {phi}")
                        states[(hemisphere,theta,phi)]=s
            if len(states)!=537:
                raise ValueError(f"Unexpected hemisphere direction count: {len(states)}")
            levels.append(states)
        rows=[]
        if levels[0].keys()!=levels[1].keys():
            raise ValueError("Native direction grids differ")
        for (hemisphere,theta,phi),s in levels[1].items():
            coarse=levels[0][(hemisphere,theta,phi)]
            p,pc=(float(np.hypot(v[1],v[2])/v[0]) for v in (s,coarse))
            err_i,err_p=abs(s[0]-coarse[0]),abs(p-pc)
            rows.append({"hemisphere":hemisphere,"theta_deg":theta,"phi_deg":phi,
                         "native_stokes":s.tolist(),"coarse_stokes":coarse.tolist(),
                         "dolp":p,"ideal_max_rejection":(1+p)/2,
                         "intensity_abs_difference":err_i,"dolp_abs_difference":err_p,
                         "passed":bool(err_i<=args.intensity_atol+args.intensity_rtol*abs(s[0])
                                       and err_p<=args.dolp_atol)})
        summary={"tau":tau,"passed":all(r["passed"] for r in rows),"directions":rows}
        for hemisphere in ("reflection","transmission"):
            valid=[r for r in rows if r["hemisphere"]==hemisphere and r["passed"]]
            summary[hemisphere]={"converged_directions":len(valid),
                "peak_converged_dolp":max((r["dolp"] for r in valid),default=None),
                "peak_converged_rejection":max((r["ideal_max_rejection"] for r in valid),default=None)}
        report["cases"].append(summary)
        (evidence/"depth-sweep.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        print(json.dumps({k:v for k,v in summary.items() if k!="directions"}),flush=True)
    if not all(c["passed"] for c in report["cases"]):
        raise ArithmeticError("Optical-depth sweep did not meet all convergence budgets")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("case","executable","output"):
        p.add_argument("--"+name,required=True)
    for name in ("intensity-rtol","intensity-atol","dolp-atol","timeout-s"):
        p.add_argument("--"+name,type=float,required=True)
    p.add_argument("--depths",type=float,nargs="+")
    p.add_argument("--levels",type=int,nargs=3,action="append",
                   metavar=("ORDERS","QUADRATURE","LEGENDRE"),
                   help="Two explicitly selected native numerical resolutions")
    args=p.parse_args()
    if args.depths:
        args.levels = args.levels or [(40,200,200),(80,240,240)]
        if (len(args.levels)!=2 or any(v<3 for level in args.levels for v in level)
                or any(b<a for a,b in zip(*args.levels))
                or args.levels[0]==args.levels[1]
                or args.levels[0][0]>=args.levels[1][0]):
            p.error("Require two increasing native resolution levels with distinct scattering orders")
        if any(not np.isfinite(t) or t<=0 for t in args.depths) or len(set(args.depths))!=len(args.depths):
            p.error("Require distinct positive finite optical depths")
        depth_sweep(args)
    else:
        run(args)
