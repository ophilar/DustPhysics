"""Convert native spectral Stokes radiance to physical XYZ and display RGB.

Use the same Mitsuba-family kernel's CIE tables and color transforms.
Integrate the piecewise-linear spectral reconstruction exactly against the
kernel's piecewise-linear 5 nm observer; retain unclipped HDR and raw Stokes.
"""
import json
from math import isfinite
from pathlib import Path
from zipfile import ZipFile
import numpy as np

from .socrates import fingerprint
from .imaging import CPU_VARIANT, select_polarized_variant


def observer_weights(wavelengths_m, *, max_gap_nm=5.):
    """Weights for exact integration of linear radiance and native linear CMFs."""
    import mitsuba as mi
    wave = np.asarray(wavelengths_m, dtype=float)*1e9
    if (wave.ndim!=1 or not 2<=len(wave)<=4096 or not np.isfinite(wave).all()
            or np.any(wave<=0) or np.any(np.diff(wave)<=0) or wave[0]>360+1e-9 or wave[-1]<830-1e-9
            or not isfinite(max_gap_nm) or not 0<max_gap_nm<=5):
        raise ValueError("Require complete ordered visible spectrum covering 360–830 nm")
    # Snap only numerical endpoint noise; no physical extrapolation.
    wave = np.where(np.abs(wave-360)<1e-9,360.,wave)
    wave = np.where(np.abs(wave-830)<1e-9,830.,wave)
    inside = (wave[:-1]<830)&(wave[1:]>360)
    if np.max(np.diff(wave)[inside])>max_gap_nm+1e-8:
        raise ValueError("Visible spectral spacing exceeds declared limit (maximum 5 nm)")
    grid = np.unique(np.r_[np.arange(360.,831.,5.),wave[(wave>360)&(wave<830)]])
    lo,hi=grid[:-1],grid[1:]
    mid=(lo+hi)/2
    half=(hi-lo)/2
    weights=np.zeros((len(wave),3))
    for sign in (-1,1):
        nodes=mid+sign*half/np.sqrt(3.)
        idx=np.searchsorted(wave,nodes,side="right")-1
        f=(nodes-wave[idx])/(wave[idx+1]-wave[idx])
        cmf=np.asarray([np.asarray(mi.cie1931_xyz(float(w)),dtype=float).reshape(3)
                        for w in nodes])
        # 683 lm/W, SI wavelength integration in metres.
        value=cmf*(683e-9*half[:,None])
        np.add.at(weights,idx,value*(1-f[:,None]))
        np.add.at(weights,idx+1,value*f[:,None])
    return weights


def render_color(run,output,*,exposure, max_frame_bytes, max_gap_nm=5.):
    """Preserve absolute XYZ and signed linear RGB; apply exposure only to PNG."""
    import mitsuba as mi
    from importlib.metadata import version
    if not isfinite(exposure) or exposure<=0 or type(max_frame_bytes) is not int or max_frame_bytes<1:
        raise ValueError("Require positive explicit exposure and frame memory budget")
    run,output=Path(run),Path(output)
    from scripts.source_acquisition import read_bounded_file
    report=json.loads(read_bounded_file(run/"report.json",max_bytes=16*1024**2))
    if (report.get("schema")!="dustphysics.spherical-render.v1" or report.get("complete") is not True
            or report.get("radiance_units")!="W m^-2 sr^-1 m^-1"):
        raise ValueError("Require complete native spectral radiance")
    source=run/"stokes.npz"
    if report["stokes_sha256"]!=fingerprint(source):
        raise ValueError("Raw Stokes fingerprint mismatch")
    if report["kernel"]!=version("eradiate-mitsuba"):
        raise ValueError("Color conversion must use the recorded native kernel release")
    select_polarized_variant(CPU_VARIANT)
    weights=observer_weights(report["wavelengths_m"],max_gap_nm=max_gap_nm)
    keys=[f"wavelength_{i:04d}" for i in range(len(weights))]
    with ZipFile(source) as z:
        members=z.infolist()
        if (len(members)!=len(keys) or {x.filename for x in members}!={k+".npy" for k in keys}
                or any(x.file_size>max_frame_bytes for x in members)):
            raise ValueError("Unexpected or oversized native spectral archive")
    xyz=None
    with np.load(source,allow_pickle=False) as ds:
        for key,w in zip(keys,weights,strict=True):
            image=ds[key]
            if (image.ndim!=3 or image.shape[-1]!=4 or not image.size
                    or image.nbytes>max_frame_bytes or not np.isfinite(image).all()
                    or np.any(image[...,0]<0)):
                raise ValueError("Invalid native Stokes frame")
            if xyz is None:
                xyz=np.zeros((*image.shape[:2],3),dtype=np.float64)
            if image.shape[:2]!=xyz.shape[:2]:
                raise ValueError("Spectral frames have different dimensions")
            xyz+=image[...,0,None]*w
    # Use native transform of XYZ basis vectors, not a duplicated matrix.
    matrix=np.stack([np.asarray(mi.xyz_to_srgb(mi.Color3f(*v)),dtype=float).reshape(3)
                     for v in np.eye(3)],axis=0)
    rgb=xyz@matrix
    if not np.isfinite(rgb).all() or np.max(np.abs(rgb))>np.finfo(np.float32).max:
        raise ArithmeticError("HDR radiance not representable")
    exposed=rgb*exposure
    if not np.isfinite(exposed).all():
        raise ArithmeticError("Exposure overflow")
    output.mkdir(parents=True,exist_ok=False)
    np.save(output/"xyz.npy",xyz,allow_pickle=False)
    np.save(output/"linear_rgb.npy",rgb,allow_pickle=False)
    hdr=mi.Bitmap(np.ascontiguousarray(rgb,dtype=np.float32))
    hdr.set_srgb_gamma(False)
    hdr.write(str(output/"linear_rgb.exr"))
    display=mi.Bitmap(np.clip(exposed,0,1).astype(np.float32))
    display.set_srgb_gamma(False)
    display.convert(mi.Bitmap.PixelFormat.RGB,mi.Struct.Type.UInt8,True).write(str(output/"preview.png"))
    result={"schema":"dustphysics.cinematic-color.v1","source_sha256":report["stokes_sha256"],
            "kernel":report["kernel"],"observer":"native CIE 1931 2-degree 5 nm table",
            "integration":"piecewise-linear radiance and CMF, exact two-point Gauss-Legendre",
            "xyz_y_units":"cd/m2","hdr_rgb":"linear Rec.709/sRGB primaries, signed and unexposed",
            "exposure":exposure,"max_gap_nm":max_gap_nm,
            "source_report_sha256":fingerprint(run/"report.json"),"display":"sRGB transfer, explicit exposure, hard gamut clipping",
            "clipped_pixel_fraction":float(np.mean(np.any((exposed<0)|(exposed>1),axis=-1))),
            "outputs":{name:fingerprint(output/name) for name in
                       ("xyz.npy","linear_rgb.npy","linear_rgb.exr","preview.png")}}
    (output/"report.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf-8")
    return result


def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--exposure",type=float,required=True)
    p.add_argument("--max-frame-bytes",type=int,required=True)
    p.add_argument("--max-gap-nm",type=float,default=5.)
    a=p.parse_args()
    render_color(a.run,a.output,exposure=a.exposure,max_frame_bytes=a.max_frame_bytes,max_gap_nm=a.max_gap_nm)


if __name__=="__main__":
    main()
