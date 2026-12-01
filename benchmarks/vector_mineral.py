"""Standalone plane-parallel mineral aerosol experiment with native vector transport.

RTSOS is an external research-only comparator. This is an illustrative
spherical mineral population using published effective refractive indices,
not a measured size distribution or a three-dimensional camera image.
"""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
from math import pi
from pathlib import Path
import subprocess

import numpy as np

from benchmarks.vector_aerosol import reflected_rows
from dustphysics.coupling import MaterialSample, Parcel, bulk_optics
from dustphysics.longwave_data import read_original_tables
from dustphysics.polarization import mueller_mixture
from dustphysics.instrument import linear_rejection


def load_materials(shortwave, longwave):
    data=json.loads(shortwave.read_text())
    niger, = (s for s in data["samples"] if s["name"]=="Niger")
    i=data["wavelengths_nm"].index(520)
    provenance,tables=read_original_tables(longwave,max_uncompressed_bytes=100000000)
    # Exact decimal node 10.00 micrometres, using the existing parser.
    lw=tables["Niger"][350].material
    if lw.wavelength_m != 1e-5:
        raise ValueError("Unexpected published wavelength")
    return {"visible":MaterialSample(520e-9,niger["n_sw"],niger["k"][i]),
            "lwir":lw}, {"shortwave_sha256":sha256(shortwave.read_bytes()).hexdigest(),
                         "longwave_sha256":provenance["archive_sha256"]}


def export_matrix(path, parcels, sample):
    # RTSOS PHMX_ASSIGN uses theta in degrees and F11,F22,F33,F44,F12,F34.
    # Native spher.f uses negative imaginary index and F11 normalized to 4pi.
    theta=np.linspace(0.,180.,3601)
    radians=np.radians(theta)
    matrix=mueller_mixture(parcels,sample,np.cos(radians),time_convention="+")
    m=matrix.phase_matrix_sr_inv
    integral=float(2*pi*np.trapezoid(m[0,0]*np.sin(radians),radians))
    moment=float(2*pi*np.trapezoid(m[0,0]*np.sin(radians)*np.cos(radians),radians))
    if abs(integral-1)>2e-4 or abs(moment-matrix.asymmetry)>2e-4:
        raise ArithmeticError("Insufficient phase-matrix angular resolution")
    coeff,=bulk_optics(parcels,1.,[sample])
    if abs(coeff.scattering_m_inv/matrix.total_scattering_cross_section_m2-1)>1e-10:
        raise ArithmeticError("Inconsistent scattering weight")
    albedo=coeff.scattering_m_inv/coeff.extinction_m_inv
    if not 0<albedo<=1:
        raise ValueError("Nonphysical single scattering albedo")
    rows=np.column_stack([theta,*(4*pi*m[i,j] for i,j in
                                 ((0,0),(1,1),(2,2),(3,3),(0,1),(2,3)))])
    with path.open("x") as f:
        f.write("      <           F11          F22          F33          F44          F12          F34\n")
        np.savetxt(f,rows,fmt="%.15e")
    return {"material":asdict(sample),"single_scattering_albedo":albedo,
            "phase_integral":integral,"phase_asymmetry":moment,
            "reference_asymmetry":matrix.asymmetry,"phase_sha256":sha256(path.read_bytes()).hexdigest()}


def native_case(directory, executable, phase_path, tau, albedo, wavelength_um,
                temperature, resolution, timeout, solar_spectrum=None):
    directory.mkdir()
    if wavelength_um > 3.0:
        if solar_spectrum is None or solar_spectrum.name != "tsis1_hsrs_binned_fs.csv" or not solar_spectrum.is_file():
            raise ValueError("Require original native TSIS-1 spectrum for LWIR")
        (directory/"auxiliary_directory").write_text(str(solar_spectrum.resolve().parent)+"\n")
    # Explicitly preserve the validated black boundary and illumination geometry.
    # Detector 1/2 are at opposite slab boundaries. Native sun zenith is 120
    # degrees measured in propagation coordinates (60 degrees from nadir).
    order,quadrature,legendre,azimuth=resolution
    (directory/"sosi.dat").write_text(
        f"-1000 0 0 0 0 0 0\n1 {tau} {albedo:.16g} {wavelength_um:.16g} {temperature} 0 0\n"
        f"-1000 0 0 0 0 0 0\n-200 0 1 1.5 0 0 0\n"
        f"{order} {quadrature} {quadrature+20}\n1 {legendre} {azimuth}\nmineral.pmtx\n")
    # Each view is a separately oriented camera; exclude the direct beam.
    angles=[0,15,30,45,60,75,89,91,105,135,150,165,180]
    (directory/"sosi.amu").write_text("1\n120\n"+str(len(angles))+" 3\n"+
                                    "\n".join(map(str,angles))+"\n0\n90\n180\n")
    (directory/"mineral.pmtx").write_bytes(phase_path.read_bytes())
    with (directory/"solver.log").open("x") as log:
        subprocess.run([str(executable),"sosi.dat","native.txt"],cwd=directory,
                       stdout=log,stderr=subprocess.STDOUT,check=True,timeout=timeout)
    result={}
    for detector,hemisphere in ((1,"reflection"),(2,"transmission")):
        for (theta,phi),s in reflected_rows(directory/"native.txt",detector).items():
            if (detector==1 and theta<90) or (detector==2 and theta>90):
                if not np.all(np.isfinite(s)) or s[0]<=0 or np.linalg.norm(s[1:])>s[0]*(1+1e-5):
                    raise ArithmeticError(f"Invalid native Stokes: {hemisphere}, {theta}, {phi}, {s}")
                result[(hemisphere,theta,phi)]=s
    if len(result)!=len(angles)*3:
        raise ValueError(f"Unexpected number of directions: {len(result)}")
    return result


def acquisition(state):
    # Angles are relative to the native per-view transverse Q axis.
    # Both settings are fixed physical analyzers for that view, not an
    # angle selected after observing the dust. No scene signal is assumed.
    out={}
    for label,angle in (("q_axis",0.),("orthogonal_q_axis",pi/2)):
        x=linear_rejection(state,parallel=1.,perpendicular=0.,angle_rad=angle)
        out[label]=float(x["rejected_fraction"])
    out["dolp"]=float(np.hypot(state[1],state[2])/state[0])
    out["ideal_max_rejection"]=(1+out["dolp"])/2
    return out


def run(args):
    import mitsuba as mi
    mi.set_variant("scalar_spectral_polarized")
    output=args.output.resolve()
    output.mkdir()
    materials,provenance=load_materials(args.shortwave,args.longwave)
    sample=materials[args.band]
    # Existing synthetic polarization fixture: 30 particles of 1 um and
    # 20 of 5 um diameter. Number ratios only; tau sets column density.
    parcels=[Parcel((0.,0.,0.),(0.,0.,0.),d,n) for d,n in ((1e-6,30.),(5e-6,20.))]
    phase=output/"mineral.pmtx"
    metadata=export_matrix(phase,parcels,sample)
    temperatures=(0.,293.15) if args.band=="lwir" else (0.,)
    report={"scope":"standalone homogeneous spherical Niger-index mineral aerosol; unpolarized collimated illumination; black boundary",
            "provenance":provenance,"optics":metadata,
            "population_diameter_m_and_relative_number":[[p.diameter_m,p.multiplicity] for p in parcels],
            "optical_depth":args.tau,"executable_sha256":sha256(args.executable.read_bytes()).hexdigest(),
            "temperature_convention":"0 K is an explicit emission-off comparator; warm dust is illustrative 293.15 K",
            "thresholds":{"relative_intensity_difference":.03,"absolute_dolp_difference":.02,
                          "absolute_fixed_rejection_difference":.01},"cases":[]}
    if args.band=="lwir":
        if args.solar_spectrum is None:
            raise ValueError("LWIR requires explicit solar spectrum")
        report["solar_spectrum_sha256"]=sha256(args.solar_spectrum.read_bytes()).hexdigest()
    by_temperature={}
    for temperature in temperatures:
        levels=[native_case(output/f"T{temperature:g}-level{i}",args.executable.resolve(),phase,
                            args.tau,metadata["single_scattering_albedo"],sample.wavelength_m*1e6,
                            temperature,res,args.timeout_s,args.solar_spectrum)
                for i,res in enumerate(((40,120,160,40),(80,180,200,60)))]
        if levels[0].keys()!=levels[1].keys():
            raise ValueError("Different native direction grids")
        rows=[]
        for (hemisphere,theta,phi),s in levels[1].items():
            coarse=levels[0][(hemisphere,theta,phi)]
            a,b=acquisition(s),acquisition(coarse)
            ei=float(abs(s[0]-coarse[0])/s[0])
            ep=abs(a["dolp"]-b["dolp"])
            er=max(abs(a[key]-b[key]) for key in ("q_axis","orthogonal_q_axis"))
            rows.append({"hemisphere":hemisphere,"theta_deg":theta,"phi_deg":phi,
                         "native_stokes":s.tolist(),"acquisition":a,
                         "relative_intensity_difference":ei,"dolp_difference":ep,
                         "fixed_rejection_difference":er,
                         "passed":bool(ei<=.03 and ep<=.02 and er<=.01)})
        case={"temperature_k":temperature,"directions":rows,
              "passed":all(r["passed"] for r in rows)}
        report["cases"].append(case)
        by_temperature[temperature]=levels[1]
        (output/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        print(json.dumps({"band":args.band,"tau":args.tau,"temperature_k":temperature,
                          "passed":case["passed"],
                          "converged_directions":sum(r["passed"] for r in rows),
                          "directions":rows},allow_nan=False),flush=True)
    if len(temperatures)==2:
        # Linearity: warm-minus-cold isolates the prescribed-temperature
        # contribution in native radiance units at unchanged illumination.
        emission=[]
        for key,s in by_temperature[293.15].items():
            delta=s-by_temperature[0.][key]
            if delta[0]<=0 or np.linalg.norm(delta[1:])>delta[0]*(1+1e-5):
                raise ArithmeticError(f"Invalid thermal difference at {key}")
            emission.append({"hemisphere":key[0],"theta_deg":key[1],"phi_deg":key[2],
                             "thermal_stokes":delta.tolist(),"acquisition":acquisition(delta)})
        report["thermal_difference"]=emission
        (output/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    if not all(c["passed"] for c in report["cases"]):
        raise ArithmeticError("Mineral vector transport outside convergence budgets")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("shortwave","longwave","executable","output"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--solar-spectrum",type=Path)
    p.add_argument("--band",choices=("visible","lwir"),required=True)
    p.add_argument("--tau",type=float,required=True)
    p.add_argument("--timeout-s",type=float,required=True)
    args=p.parse_args()
    if not np.isfinite(args.tau) or args.tau<=0 or not np.isfinite(args.timeout_s) or args.timeout_s<=0:
        p.error("Require finite positive depth and timeout")
    run(args)
