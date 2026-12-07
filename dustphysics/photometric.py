"""Convert wavelength-resolved Stokes radiance to a display image.

Use the existing native Mitsuba CIE 1931 color matching functions and
XYZ-to-linear-sRGB conversion. Integrate radiance, not polarized intensity
magnitude. Preserve unclipped HDR and keep display exposure separate.
"""
import argparse
import json
from math import isfinite, sqrt
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from .socrates import fingerprint
from .imaging import select_polarized_variant, CPU_VARIANT


def color_weights(wavelengths_m, *, max_gap_nm):
    """Exact quadrature for piecewise-linear radiance and native CIE tables.

    A caller-selected sampling budget limits spectral gaps, not the actual
    error of the simulated spectrum. The CIE support must be fully covered.
    """
    import mitsuba as mi

    wave = np.asarray(wavelengths_m, dtype=float)
    if (wave.ndim != 1 or not 2 <= len(wave) <= 4096 or not np.isfinite(wave).all()
            or np.any(wave <= 0) or np.any(np.diff(wave) <= 0)
            or not isfinite(max_gap_nm) or max_gap_nm <= 0):
        raise ValueError("Require ordered spectral nodes and positive gap limit")
    nm = wave * 1e9
    lo, hi = float(mi.MI_CIE_MIN), float(mi.MI_CIE_MAX)
    if nm[0] > lo + 1e-9 or nm[-1] < hi - 1e-9:
        raise ValueError("Spectrum must cover the full native CIE wavelength range")
    # Correct only floating-point representation of exact support endpoints.
    nm = np.where(np.abs(nm-lo)<1e-9,lo,nm)
    nm = np.where(np.abs(nm-hi)<1e-9,hi,nm)
    left, right = nm[:-1], nm[1:]
    if np.any((right>lo)&(left<hi)&((right-left)>max_gap_nm+1e-9)):
        raise ValueError("Visible spectral sampling gap exceeds requested limit")
    # Pinned upstream native CIE table has 95 samples at 5 nm intervals.
    knots = np.unique(np.r_[np.linspace(lo,hi,95),nm[(nm>lo)&(nm<hi)]])
    xyz = np.zeros((len(wave),3),dtype=np.float64)
    for a,b in zip(knots[:-1],knots[1:]):
        mid, half = (a+b)/2, (b-a)/2
        for x in (mid-half/sqrt(3),mid+half/sqrt(3)):
            i = int(np.searchsorted(nm,x)-1)
            t = (x-nm[i])/(nm[i+1]-nm[i])
            cmf = np.asarray(mi.cie1931_xyz(float(x)),dtype=float).reshape(3)
            # Radiance is per metre of wavelength. 683 lm/W gives photometric Y.
            value = cmf * (half*1e-9*683.)
            xyz[i] += (1-t)*value
            xyz[i+1] += t*value
    # Use the native conversion rather than maintaining a duplicate color matrix.
    rgb = np.asarray([np.asarray(mi.xyz_to_srgb(mi.Color3f(v.tolist())),dtype=float).reshape(3)
                      for v in xyz])
    return xyz,rgb


def render_display(run, output, *, white_luminance_cd_m2, max_gap_nm):
    import mitsuba as mi
    from PIL import Image
    from importlib.metadata import version

    if not isfinite(white_luminance_cd_m2) or white_luminance_cd_m2 <= 0:
        raise ValueError("Require explicit positive display reference white luminance")
    run,output = Path(run),Path(output)
    report_path = run/"report.json"
    report = json.loads(report_path.read_text(encoding="utf-8"))
    archive_path = run/"stokes.npz"
    if (report["schema"]!="dustphysics.spherical-render.v1" or report["complete"] is not True
            or report["radiance_units"]!="W m^-2 sr^-1 m^-1"
            or report["stokes_sha256"]!=fingerprint(archive_path)):
        raise ValueError("Require complete fingerprinted spectral radiance evidence")
    select_polarized_variant(CPU_VARIANT)
    xyz_weights,rgb_weights = color_weights(report["wavelengths_m"],max_gap_nm=max_gap_nm)
    names = [f"wavelength_{i:04d}" for i in range(len(rgb_weights))]
    with ZipFile(archive_path) as zipfile:
        members=zipfile.infolist()
        if (len(members)!=len(names) or {m.filename for m in members}!={n+".npy" for n in names}
                or any(m.file_size>16_777_216*4*8+65536 for m in members)):
            raise ValueError("Invalid or oversized Stokes archive")
    xyz=rgb=None
    with np.load(archive_path,allow_pickle=False) as archive:
        for i,name in enumerate(names):
            image=archive[name]
            if (image.ndim!=3 or image.shape[-1]!=4 or not 1<=image.shape[0]*image.shape[1]<=16_777_216
                    or not np.isfinite(image).all() or np.any(image[...,0]<0)):
                raise ValueError("Invalid spectral Stokes image")
            intensity=image[...,0]
            if xyz is None:
                xyz=np.zeros((*intensity.shape,3),dtype=np.float64)
                rgb=np.zeros_like(xyz)
            if intensity.shape!=xyz.shape[:2]:
                raise ValueError("Inconsistent native film shapes")
            xyz += intensity[...,None]*xyz_weights[i]
            rgb += intensity[...,None]*rgb_weights[i]
    if not np.isfinite(xyz).all() or not np.isfinite(rgb).all():
        raise ArithmeticError("Nonfinite photometric image")
    linear=rgb/white_luminance_cd_m2
    if np.max(np.abs(linear))>np.finfo(np.float32).max:
        raise ValueError("HDR outside EXR float32 range")
    # The HDR retains signed out-of-gamut RGB and values above display white.
    # Native Mitsuba Bitmap performs the standard sRGB transfer for PNG.
    output.mkdir(parents=True,exist_ok=False)
    np.save(output/"xyz_cd_m2.npy",xyz,allow_pickle=False)
    bitmap=mi.Bitmap(np.ascontiguousarray(linear,dtype=np.float32))
    bitmap.set_srgb_gamma(False)
    bitmap.write(str(output/"linear.exr"))
    preview=mi.Bitmap(np.ascontiguousarray(np.clip(linear,0,1),dtype=np.float32))
    preview.set_srgb_gamma(False)
    preview=preview.convert(mi.Bitmap.PixelFormat.RGB,mi.Struct.Type.UInt8,True)
    Image.fromarray(np.asarray(preview)).save(output/"preview.png")
    manifest={"schema":"dustphysics.photometric-display.v1","source_report_sha256":fingerprint(report_path),
        "source_stokes_sha256":report["stokes_sha256"],"kernel":version("eradiate-mitsuba"),
        "observer":"native CIE 1931 2 degree","white_luminance_cd_m2":white_luminance_cd_m2,
        "max_gap_nm":max_gap_nm,"max_Y_cd_m2":float(xyz[...,1].max()),
        "out_of_gamut_pixel_fraction":float(np.mean(np.any((linear<0)|(linear>1),axis=-1))),
        "scope":"Physical spectral radiance integration; explicit reference white; display-only clipping",
        "files":{name:fingerprint(output/name) for name in ("xyz_cd_m2.npy","linear.exr","preview.png")}}
    with (output/"report.json").open("x",encoding="utf-8") as stream:
        json.dump(manifest,stream,indent=2,allow_nan=False)
    return manifest


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--white-luminance-cd-m2",type=float,required=True)
    parser.add_argument("--max-gap-nm",type=float,required=True)
    a=parser.parse_args()
    render_display(a.run,a.output,white_luminance_cd_m2=a.white_luminance_cd_m2,max_gap_nm=a.max_gap_nm)


if __name__=="__main__":
    main()
