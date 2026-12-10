"""Native single-particle and two-body interaction comparison."""
import argparse
from dataclasses import asdict
from pathlib import Path
from math import pi
import json
from importlib.metadata import version
import numpy as np
import miepython
from dustphysics.scattering import SphereCase, mie_sphere, discrepancy
from dustphysics.pair_reference import pair_reference
from dustphysics.dda_geometry import AxisymmetricGeometry,native_geometry,normalized_intensity
from benchmarks.foam_pulse_optics import shortwave_samples
from dustphysics.polarization import mueller_from_weights
from benchmarks.measured_dust_polarization import linear_depolarization
from dustphysics.scattering import mie_cross_sections
from scripts.source_acquisition import read_bounded_file,sha256_file

def benchmark(executable, output):
    output = Path(output).resolve()
    output.mkdir(parents=True,exist_ok=False)
    # Subwavelength, absorbing synthetic material. The pair has the same
    # total material volume as the equivalent sphere, but two smaller spheres.
    case = SphereCase(1e-7,5.5e-7,1.5,.01)
    constituent = SphereCase(case.radius_m/2**(1/3),case.wavelength_m,case.n,case.k)
    single = mie_sphere(constituent)
    independent = {k:2*pi*constituent.radius_m**2*v for k,v in asdict(single).items()}
    report = {"case":asdict(case),"constituent":asdict(constituent),
              "independent_pair_cross_sections_m2":independent,
              "miepython":version("miepython"),"attempts":[],
              "scope":"fixed orientation; native ADDA Mueller convention; empirical grid comparison",
              "accepted":False}
    geometries = (("sphere",None),("prolate",AxisymmetricGeometry("ellipsoid",1.5)),
                  ("pair",AxisymmetricGeometry("bisphere",1.25)),
                  ("pair-2",AxisymmetricGeometry("bisphere",2.0)),
                  ("pair-3",AxisymmetricGeometry("bisphere",3.0)))
    previous = {}
    for grid in (16,24,32):
        for name,geometry in geometries:
            eff,theta,matrix = native_geometry(case,geometry,grid,executable,
                         output/f"{name}-{grid}",intervals=180,residual_exponent=8,
                         timeout_seconds=180)
            mu,intensity = normalized_intensity(theta,matrix)
            row = {"name":name,"grid":grid,"geometry":asdict(geometry) if geometry else "sphere",
                   "efficiencies":asdict(eff),"cross_sections_m2":{
                    key:pi*case.radius_m**2*v for key,v in asdict(eff).items()}}
            if name=="sphere":
                ref = mie_sphere(case)
                row["efficiency_errors"],row["efficiency_accepted"] = discrepancy(eff,ref,.002,.03)
                expected = miepython.i_unpolarized(complex(case.n,-case.k),
                        2*pi*case.radius_m/case.wavelength_m,mu,norm="one")
                row["angular_l1_error"] = float(2*pi*np.trapezoid(np.abs(intensity-expected),mu))
            if geometry is not None and geometry.kind=="bisphere":
                row["interaction_relative_difference"] = {
                    key:(row["cross_sections_m2"][key]-value)/value for key,value in independent.items()}
                separation=geometry.ratio*2*constituent.radius_m
                incoherent,coherent=pair_reference(constituent,separation,mu)
                integrated=float(2*pi*np.trapezoid(coherent,mu))
                native=intensity*row["cross_sections_m2"]["scattering"]
                row["separation_m"]=separation
                row["coherent_uncoupled_scattering_m2"]=integrated
                row["coherent_vs_incoherent_relative_difference"]=(integrated-independent["scattering"])/independent["scattering"]
                row["native_vs_coherent_relative_difference"]=(row["cross_sections_m2"]["scattering"]-integrated)/integrated
                row["native_vs_coherent_angular_l1_relative"]=float(2*pi*np.trapezoid(np.abs(native-coherent),mu)/integrated)
            if name in previous:
                old,old_intensity = previous[name]
                row["successive_efficiency_errors"],row["successive_efficiency_accepted"] = discrepancy(eff,old,.002,.05)
                row["successive_angular_l1"] = float(2*pi*np.trapezoid(np.abs(intensity-old_intensity),mu))
            previous[name]=(eff,intensity)
            report["attempts"].append(row)
            (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    final = report["attempts"][-len(geometries):]
    report["accepted"] = all(row["successive_efficiency_accepted"] and row["successive_angular_l1"]<=.05 for row in final) and final[0]["efficiency_accepted"] and final[0]["angular_l1_error"]<=.03
    (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"accepted":report["accepted"],"final":final},indent=2))
    return report

def mineral_morphology(executable, output, material, measured):
    """Matched-volume fixed-axis ADDA spheroid screen, not random orientations."""
    output=Path(output).resolve()
    output.mkdir(parents=True,exist_ok=False)
    material,measured=Path(material),Path(measured)
    observation=json.loads(read_bounded_file(measured,max_bytes=1024**2))
    sample,=shortwave_samples(json.loads(read_bounded_file(material,max_bytes=1024**2)),
                              [observation["wavelength_nm"]])
    report={"scope":"Fixed incidence along the symmetry axis; synthetic spheroid ratios, not orientation-averaged natural dust. Laboratory comparison is unmatched in size and composition.",
            "source_sha256":{str(p):sha256_file(p) for p in (material,measured)},
            "measurement":observation,"attempts":[]}
    for diameter in (0.5e-6,1e-6):
        case=SphereCase(diameter/2,sample.wavelength_m,sample.n,sample.k)
        _,g=mie_cross_sections(case)
        reference=mueller_from_weights(case.wavelength_m,[(case,1.,g)],[0.],time_convention="+")
        phase=reference.phase_matrix_sr_inv[:,:,0]
        mie_pol=-float(phase[0,1]/phase[0,0])
        for name,geometry in (("sphere",None),("oblate",AxisymmetricGeometry("ellipsoid",2/3)),
                              ("prolate",AxisymmetricGeometry("ellipsoid",1.5))):
            previous=None
            for grid in (32,48):
                eff,theta,matrix=native_geometry(case,geometry,grid,executable,
                    output/f"{diameter*1e6:g}um-{name}-{grid}",intervals=180,
                    residual_exponent=8,timeout_seconds=300)
                side,=np.flatnonzero(theta==90.)
                m=matrix[side]
                if m[0,0]<=0:
                    raise ValueError("Undefined native 90-degree polarization")
                pol=-float(m[0,1]/m[0,0])
                row={"diameter_m":diameter,"geometry":name,"grid":grid,
                     "native_efficiencies":asdict(eff),"native_minus_s12_over_s11":pol,
                     "native_minus_s21_over_s11":-float(m[1,0]/m[0,0]),
                     "native_s22_over_s11":float(m[1,1]/m[0,0]),
                     "native_side_mueller_relative_to_s11":(m/m[0,0]).tolist(),
                     "mie_minus_f12_over_f11":mie_pol,
                     "native_ideal_side_rejection_percent":50*(1+float(np.hypot(m[1,0],m[2,0])/m[0,0])),
                     "sphere_signed_comparison_difference":pol-mie_pol if geometry is None else None,
                     "successive_polarization_difference":pol-previous if previous is not None else None}
                previous=pol
                report["attempts"].append(row)
                (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
                print(json.dumps(row,allow_nan=False),flush=True)
    return report


def orientation_pilot_plan(diameter_um, grids=None, timeout_seconds=1800, *, sphere_control_only=False):
    """Explicit finite native refinement plan; preserve the established default."""
    if isinstance(diameter_um,bool) or not np.isfinite(diameter_um) or not .5<=diameter_um<=2.:
        raise ValueError("Require pilot diameter in 0.5–2 µm")
    grids = tuple(grids) if grids is not None else ((24,32,40) if diameter_um<=.5 else (32,40,48))
    if (len(grids)<3 or any(type(g) is not int or g<2 or g%2 for g in grids)
            or any(a>=b for a,b in zip(grids,grids[1:]))):
        raise ValueError("Require at least three strictly increasing even lattice grids")
    if isinstance(timeout_seconds,bool) or not np.isfinite(timeout_seconds) or timeout_seconds<=0:
        raise ValueError("Require finite positive timeout per native call")
    if type(sphere_control_only) is not bool:
        raise ValueError("Require explicit boolean sphere-control selection")
    geometries = ("sphere",) if sphere_control_only else ("sphere","oblate","prolate")
    stages = [(grid,"fine") for grid in grids[:-1]] + [(grids[-1],"coarse"),(grids[-1],"fine")]
    return {"grids":grids,"stages":stages,"geometries":geometries,
            "timeout_seconds":timeout_seconds,"planned_native_calls":len(stages)*len(geometries)}


def averaged_mineral_morphology(executable, output, material, measured, orientation_coarse, orientation_fine, *,
                                diameter_um=0.5, grids=None, timeout_seconds=1800, sphere_control_only=False):
    """Native random-orientation pilot; retain full matrices and cross sections."""
    plan=orientation_pilot_plan(diameter_um,grids,timeout_seconds,sphere_control_only=sphere_control_only)
    output=Path(output).resolve()
    output.mkdir(parents=True,exist_ok=False)
    material,measured,orientation_coarse,orientation_fine=map(Path,
        (material,measured,orientation_coarse,orientation_fine))
    observation=json.loads(read_bounded_file(measured,max_bytes=1024**2))
    sample,=shortwave_samples(json.loads(read_bounded_file(material,max_bytes=1024**2)),
                              [observation["wavelength_nm"]])
    case=SphereCase(diameter_um*0.5e-6,sample.wavelength_m,sample.n,sample.k)
    _,g=mie_cross_sections(case)
    report={"scope":"Native ADDA orientation averaging; equal volume particles, hypothetical spheroid ratios; not size-converged or validated against matched dust.",
            "case":asdict(case),"source_sha256":{str(p):sha256_file(p) for p in
                (material,measured,orientation_coarse,orientation_fine)},
            "measurement":observation,"attempts":[],
            "admission_budget":{"matrix_l1":.01,"side_polarization":.01,
                                "symmetry_l1":.001,"sphere_mie_l1":.01,
                                "efficiency_relative":.02}}
    previous={}
    grids=plan["grids"]
    report["lattice_grids"]=list(grids)
    report["pilot_scope"]="sphere_control_only" if sphere_control_only else "morphology_panel"
    report["planned_native_calls"]=plan["planned_native_calls"]
    report["native_timeout_seconds"]=timeout_seconds
    geometries={"sphere":None,"oblate":AxisymmetricGeometry("ellipsoid",2/3),
                "prolate":AxisymmetricGeometry("ellipsoid",1.5)}
    report["admission_budget"]["backscatter_ratio"]=.01
    # Only compare laboratory measurements at the simulated wavelength.
    references=[r for r in observation.get("backscatter_linear_depolarization",[])
                if r["wavelength_nm"]==observation["wavelength_nm"]]
    for grid,level in plan["stages"]:
        parameters=orientation_fine if level=="fine" else orientation_coarse
        for name in plan["geometries"]:
            geometry=geometries[name]
            eff,theta,matrix=native_geometry(case,geometry,grid,executable,
                output/f"{name}-{grid}-{level}",intervals=180,
                residual_exponent=8,timeout_seconds=timeout_seconds,orientation_parameters=parameters)
            mu,intensity=normalized_intensity(theta,matrix)
            values=matrix[::-1]
            integral=2*pi*np.trapezoid(values[:,0,0],mu)
            normalized=values/integral
            expected=np.moveaxis(mueller_from_weights(case.wavelength_m,[(case,1.,g)],mu,
                                   time_convention="+").phase_matrix_sr_inv,-1,0)
            index,=np.flatnonzero(theta==90.)
            m=matrix[index]
            if m[0,0]<=0:
                raise ValueError("Undefined native side-scattering polarization")
            # Compare the six mirror-symmetric random-orientation entries;
            # retain all 16 raw elements in the native result. Do not convert
            # circular convention until independently admitted.
            mask=np.ones((4,4),dtype=bool)
            for i,j in ((0,0),(0,1),(1,0),(1,1),(2,2),(2,3),(3,2),(3,3)):
                mask[i,j]=False
            side=-float(m[1,0]/m[0,0])
            row={"geometry":name,"grid":grid,"orientation_level":level,
                 "efficiencies":asdict(eff),"normalized_mueller_asymmetry":float(2*pi*np.trapezoid(mu*intensity,mu)),
                 "minus_s21_over_s11":side,"minus_s12_over_s11":-float(m[0,1]/m[0,0]),
                 "s22_over_s11":float(m[1,1]/m[0,0]),
                 "ideal_side_rejection_percent":50*(1+float(np.hypot(m[1,0],m[2,0])/m[0,0])),
                 "forbidden_matrix_entry_integrated_l1":float(np.max(2*pi*np.trapezoid(abs(normalized[:,mask]),mu,axis=0))),
                 "reciprocity_s12_s21_integrated_l1":float(2*pi*np.trapezoid(abs(normalized[:,0,1]-normalized[:,1,0]),mu)),
                 "sphere_m11_l1":float(2*pi*np.trapezoid(abs(intensity-expected[:,0,0]),mu)) if geometry is None else None,
                 "sphere_m12_signed_l1":float(2*pi*np.trapezoid(abs(normalized[:,0,1]-expected[:,0,1]),mu)) if geometry is None else None,
                 "sphere_m34_same_sign_l1":float(2*pi*np.trapezoid(abs(normalized[:,2,3]-expected[:,2,3]),mu)) if geometry is None else None,
                 "sphere_m34_opposite_sign_l1":float(2*pi*np.trapezoid(abs(normalized[:,2,3]+expected[:,2,3]),mu)) if geometry is None else None}
            ratios={}
            for reference in references:
                angle=reference["angle_deg"]
                index,=np.flatnonzero(theta==angle)
                try:
                    ratio=linear_depolarization(matrix[index])
                    ratios[str(angle)]={"predicted":ratio,
                        "difference":None if ratio is None else ratio-reference["ratio"],
                        "reference":reference}
                except ValueError as exc:
                    # Retain evidence when a coarse quadrature violates the
                    # reciprocal-matrix assumptions of the laboratory metric.
                    ratios[str(angle)]={"predicted":None,"difference":None,
                        "reference":reference,"invalid_reason":str(exc)}
            row["backscatter_linear_depolarization"]=ratios
            def compare(prior,axis):
                old_matrix,old_side,old_eff,old_ratios=prior
                changes=[abs(value["predicted"]-old_ratios[key]["predicted"])
                         if value["predicted"] is not None and old_ratios[key]["predicted"] is not None else None
                         for key,value in ratios.items()]
                row[f"{axis}_backscatter_ratio_max_difference"]=(max(changes)
                    if changes and all(v is not None for v in changes) else None)
                row[f"{axis}_matrix_max_l1"]=float(np.max(2*pi*np.trapezoid(abs(normalized-old_matrix),mu,axis=0)))
                row[f"{axis}_side_polarization_difference"]=side-old_side
                row[f"{axis}_efficiency_max_relative"]=max(abs(getattr(eff,k)-getattr(old_eff,k))/getattr(old_eff,k)
                    for k in ("extinction","absorption","scattering"))
            if level=="fine" and (name,"fine") in previous:
                compare(previous[(name,"fine")],"lattice")
            if grid==grids[-1] and level=="fine":
                compare(previous[(name,"coarse")],"orientation")
            previous[(name,level)]=(normalized,side,eff,ratios)
            report["attempts"].append(row)
            (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
            print(json.dumps(row,allow_nan=False),flush=True)
    budget=report["admission_budget"]
    final=report["attempts"][-len(plan["geometries"]):]
    for row in final:
        checks={}
        for axis in ("orientation","lattice"):
            checks.update({f"{axis}_matrix":row[f"{axis}_matrix_max_l1"]<=budget["matrix_l1"],
                f"{axis}_side":abs(row[f"{axis}_side_polarization_difference"])<=budget["side_polarization"],
                f"{axis}_efficiency":row[f"{axis}_efficiency_max_relative"]<=budget["efficiency_relative"]})
            if references:
                difference=row[f"{axis}_backscatter_ratio_max_difference"]
                checks[f"{axis}_backscatter"]=difference is not None and difference<=budget["backscatter_ratio"]
        checks.update({"mirror_symmetry":row["forbidden_matrix_entry_integrated_l1"]<=budget["symmetry_l1"],
                       "reciprocity":row["reciprocity_s12_s21_integrated_l1"]<=budget["symmetry_l1"]})
        if row["geometry"]=="sphere":
            checks.update({"mie_m11":row["sphere_m11_l1"]<=budget["sphere_mie_l1"],
                "mie_m12":row["sphere_m12_signed_l1"]<=budget["sphere_mie_l1"],
                "mie_m34_opposite_sign":row["sphere_m34_opposite_sign_l1"]<=budget["sphere_mie_l1"]
                    and row["sphere_m34_opposite_sign_l1"]<row["sphere_m34_same_sign_l1"]})
        row["pilot_admission_checks"]=checks
    report["sphere_control_admitted"]=all(next(row for row in final if row["geometry"]=="sphere")["pilot_admission_checks"].values())
    report["pilot_admitted"]=not sphere_control_only and all(all(row["pilot_admission_checks"].values()) for row in final)
    (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({"pilot_scope":report["pilot_scope"],"sphere_control_admitted":report["sphere_control_admitted"],
        "pilot_admitted":report["pilot_admitted"],
        "final_checks":{row["geometry"]:row["pilot_admission_checks"] for row in final}},allow_nan=False),flush=True)
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--adda",required=True)
    p.add_argument("--output",required=True)
    p.add_argument("--mineral-material",type=Path)
    p.add_argument("--measured-dust",type=Path)
    p.add_argument("--diameter-um",type=float,default=0.5,help="Volume-equivalent diameter for native orientation pilot")
    p.add_argument("--orientation-coarse",type=Path)
    p.add_argument("--orientation-fine",type=Path)
    p.add_argument("--orientation-grids",type=int,nargs="+",help="Explicit increasing even lattice grids")
    p.add_argument("--orientation-timeout-seconds",type=float,help="Explicit per-call native timeout")
    p.add_argument("--sphere-control-only",action="store_true",help="Qualify the sphere control without a morphology panel")
    args=p.parse_args()
    if args.orientation_coarse is None and (args.orientation_grids is not None
            or args.orientation_timeout_seconds is not None or args.sphere_control_only):
        p.error("Refinement options require both orientation quadratures")
    if (args.orientation_coarse is None)!=(args.orientation_fine is None):
        p.error("Supply both orientation quadratures")
    if args.orientation_coarse is not None and (args.mineral_material is None or args.measured_dust is None):
        p.error("Orientation averaging requires mineral and laboratory references")
    if (args.mineral_material is None)!=(args.measured_dust is None):
        p.error("Supply both mineral material and measured dust reference")
    if args.orientation_coarse is not None:
        averaged_mineral_morphology(args.adda,args.output,args.mineral_material,args.measured_dust,
                                    args.orientation_coarse,args.orientation_fine,diameter_um=args.diameter_um,
                                    grids=args.orientation_grids,
                                    timeout_seconds=1800 if args.orientation_timeout_seconds is None else args.orientation_timeout_seconds,
                                    sphere_control_only=args.sphere_control_only)
    elif args.mineral_material is not None:
        mineral_morphology(args.adda,args.output,args.mineral_material,args.measured_dust)
    else:
        raise SystemExit(0 if benchmark(args.adda,args.output)["accepted"] else 1)
