"""Independent, opt-in CUDA admission experiment using native PMCX 0.8.1.

This is an exact lossless monodisperse sphere slab, not a substitute for
absorbing mineral mixtures or the admitted Eradiate camera model.
No CPU or OpenCL fallback. Install the separately reviewed GPU wheel in
an isolated research environment; this project does not vendor MCX.
"""
import argparse
import json
from math import exp, isfinite, sqrt
from pathlib import Path
from time import perf_counter

import numpy as np

from dustphysics.scattering import SphereCase, mie_cross_sections


def slab_configuration(*, wavelength_m, radius_m, n, k, thickness_m,
                       tau, shape, photons, seed, gpu_id, gate_s):
    if k != 0:
        raise ValueError("MCX Mie polarization currently requires lossless spheres")
    if not all(isfinite(v) and v > 0 for v in
               (wavelength_m,radius_m,n,thickness_m,tau,gate_s)) or n == 1:
        raise ValueError("Require positive physical parameters and nontrivial real index")
    if len(shape) != 3 or any(type(v) is not int or v < 1 for v in shape):
        raise ValueError("Require positive integer XYZ slab shape")
    if any(type(v) is not int or v < 1 for v in (photons,seed,gpu_id)):
        raise ValueError("Require positive explicit photon count, seed and CUDA device")
    if photons > 2_000_000 or np.prod(shape,dtype=object)>1_000_000:
        raise ValueError("Admission experiment exceeds reviewed photon or voxel budget")
    if gate_s <= thickness_m / 299792458:
        raise ValueError("Time gate must include the ballistic path")
    cross,_ = mie_cross_sections(SphereCase(radius_m,wavelength_m,n,k))
    scattering = tau/thickness_m
    density = scattering/cross[2]
    if not isfinite(density) or density <= 0:
        raise ValueError("Nonphysical scattering number density")
    if density*(4*np.pi/3)*radius_m**3 >= 1:
        raise ValueError("Particle solid fraction is nonphysical")
    voxel_m = thickness_m/shape[2]
    # SI -> MCX millimetres, micrometres, inverse cubic micrometres.
    cfg = dict(vol=np.ones(shape,dtype=np.uint8,order="F"),
               unitinmm=voxel_m*1e3,
               polprop=np.array([[0.,radius_m*1e6,density*1e-18,n,1.]],dtype=np.float64),
               prop=np.array([[0.,0.,1.,1.],[0.,0.,1.,1.]],dtype=np.float64),
               srctype="planar",srcpos=[0.,0.,0.],issrcfrom0=1,
               srcparam1=[shape[0],0,0,0],srcparam2=[0,shape[1],0,0],
               srcdir=[0.,0.,1.],srciquv=[1.,1.,0.,0.],
               gpuid=gpu_id,autopilot=1,seed=seed,nphoton=photons,maxdetphoton=photons,
               tstart=0.,tend=gate_s,tstep=gate_s,**{"lambda":wavelength_m*1e9},
               isreflect=0,minenergy=0.,bc="cc_cc_001001",
               issavedet=1,issave2pt=0,savedetflag="dspxvwi")
    reference = dict(scattering_m_inv=scattering,number_density_m3=density,
                     optical_depth=tau,ballistic_transmission=exp(-tau))
    return cfg,reference


def analyse_exit(detp, *, photons, reference, tolerance):
    """Use native detector records; do not infer missing photons or Stokes values."""
    if not isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Require a positive numerical tolerance")
    stokes = np.asarray(detp["s"],dtype=np.float64)
    direction = np.asarray(detp["v"],dtype=np.float64)
    counts = np.asarray(detp["nscat"]).reshape(-1)
    initial = np.asarray(detp["w0"],dtype=np.float64).reshape(-1)
    if (stokes.ndim!=2 or stokes.shape[1]!=4 or direction.shape!=(len(stokes),3)
            or len(counts)!=len(stokes) or len(initial)!=len(stokes)
            or not len(stokes) or len(stokes)>photons):
        raise ValueError("Invalid native detector record layout")
    if not all(np.isfinite(x).all() for x in (stokes,direction,initial)):
        raise ArithmeticError("Nonfinite native detector records")
    if np.any(initial<0) or np.any(stokes[:,0]<-tolerance):
        raise ArithmeticError("Negative native photon intensity")
    if np.any(np.linalg.norm(stokes[:,1:],axis=1)>stokes[:,0]+tolerance):
        raise ArithmeticError("Native Stokes cone violation")
    # Lateral boundaries are cyclic. The two z faces are the only exits.
    forward = direction[:,2]>0
    ballistic = forward & (counts==0)
    # Lossless particles, matched host, no roulette: unit initial weights.
    if not np.allclose(initial,1.,rtol=0,atol=tolerance):
        raise ArithmeticError("Unexpected incident photon weights")
    expected=reference["ballistic_transmission"]
    observed=float(np.sum(stokes[ballistic,0]*initial[ballistic])/photons)
    sigma=sqrt(expected*(1-expected)/photons)
    escaped=float(np.sum(stokes[:,0]*initial)/photons)
    # Rotate each native meridian basis into the detector-plane convention
    # used in the upstream polarized photon example. No camera equivalence.
    phi=np.arctan2(direction[:,1],direction[:,0])
    rotated=stokes.copy()
    rotated[:,1]=stokes[:,1]*np.cos(2*phi)+stokes[:,2]*np.sin(2*phi)
    rotated[:,2]=-stokes[:,1]*np.sin(2*phi)+stokes[:,2]*np.cos(2*phi)
    integrated=rotated*initial[:,None]
    result=dict(detected=int(len(stokes)),escaped_intensity=escaped,
                ballistic_transmission=observed,expected_ballistic=expected,
                ballistic_standard_error=sigma,
                reflected_stokes=(integrated[~forward].sum(axis=0)/photons).tolist(),
                transmitted_stokes=(integrated[forward].sum(axis=0)/photons).tolist(),
                passed=bool(abs(observed-expected)<=5*sigma+tolerance
                            and abs(escaped-1)<=tolerance))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("wavelength-m","radius-m","n","k","thickness-m","tau","gate-s","tolerance"):
        parser.add_argument("--"+key,type=float,required=True)
    for key in ("photons","seed","gpu-id"):
        parser.add_argument("--"+key,type=int,required=True)
    parser.add_argument("--shape",nargs=3,type=int,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    values=vars(args).copy()
    output=values.pop("output")
    tolerance=values.pop("tolerance")
    cfg,reference=slab_configuration(**values)
    import pmcx
    from importlib.metadata import version
    if version("pmcx")!="0.8.1":
        raise RuntimeError("Use reviewed PMCX 0.8.1 CUDA research environment")
    if not pmcx.gpuinfo():
        raise RuntimeError("No native CUDA device enumerated")
    output.mkdir(parents=True,exist_ok=False)
    start=perf_counter()
    result=pmcx.mcxlab(cfg,"cuda")
    elapsed=perf_counter()-start
    detp=result["detp"]
    np.savez_compressed(output/"native-detector.npz",
                       **{k:np.asarray(detp[k]) for k in ("s","v","nscat","w0","p","ppath")})
    report=analyse_exit(detp,photons=args.photons,reference=reference,tolerance=tolerance)
    report.update(backend="pmcx-cuda",package_version=version("pmcx"),
                  native_version=str(pmcx.version()),gpu_info=pmcx.gpuinfo(),
                  elapsed_s=elapsed,configuration=values,reference=reference,
                  scope="lossless monodisperse matched slab; not mineral dust camera acceptance")
    (output/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    if not report["passed"]:
        raise ArithmeticError("GPU slab admission failed; inspect retained native evidence")


if __name__=="__main__":
    main()
