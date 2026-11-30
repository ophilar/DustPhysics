"""Mitsuba volume interface for scalar monochromatic independent scattering.

A single physical wavelength is represented as an achromatic scalar channel,
not as RGB color or an approximation to a spectral sensor. Grid cells use
nearest-neighbor interpolation to preserve piecewise-constant coefficients.
"""
from dataclasses import dataclass
from math import isfinite
from .coupling import UniformGrid, BulkOptics

@dataclass(frozen=True)
class OpticalVolume:
    grid: UniformGrid
    wavelength_m: float
    extinction: object
    albedo: object

def make_volume(grid, wavelength_m, cells):
    import numpy as np
    if not isfinite(wavelength_m) or wavelength_m <= 0:
        raise ValueError("Wavelength must be finite and positive")
    # Mitsuba volume arrays are (z, y, x, channel).
    shape = tuple(reversed(grid.shape))+(1,)
    extinction = np.zeros(shape,dtype=np.float32)
    albedo = np.zeros(shape,dtype=np.float32)
    for index, rows in cells.items():
        if len(index) != 3 or not all(type(i) is int and 0 <= i < n for i,n in zip(index,grid.shape)):
            raise ValueError(f"Invalid optical cell: {index}")
        matches = [row for row in rows if row.wavelength_m == wavelength_m]
        if len(matches) != 1:
            raise ValueError(f"Missing or duplicate wavelength in cell {index}")
        row = matches[0]
        e,a,s = row.extinction_m_inv,row.absorption_m_inv,row.scattering_m_inv
        if not all(isfinite(v) and v >= 0 for v in (e,a,s)):
            raise ValueError(f"Nonphysical coefficients in cell {index}")
        if not np.isclose(e,a+s,rtol=1e-12,atol=0):
            raise ValueError(f"Optical balance violated in cell {index}")
        zyx = tuple(reversed(index))+(0,)
        if e > np.finfo(np.float32).max or (e and e < np.finfo(np.float32).smallest_subnormal):
            raise ValueError(f"Extinction is outside Mitsuba float32 range in cell {index}")
        extinction[zyx] = e
        albedo[zyx] = s/e if e else 0
    return OpticalVolume(grid,wavelength_m,extinction,albedo)

def native_grid_volume(grid, array):
    """One authoritative transform and reconstruction for all native volumes."""
    import mitsuba as mi
    if mi.variant() is None:
        raise RuntimeError("Select a Mitsuba variant before creating volumes")
    scale = [n*h for n,h in zip(grid.shape,grid.spacing_m)]
    transform = mi.ScalarTransform4f.translate(grid.origin_m) @ mi.ScalarTransform4f.scale(scale)
    return mi.load_dict({"type":"gridvolume","grid":mi.VolumeGrid(array),
                         "filter_type":"nearest","raw":True,"to_world":transform})

def mitsuba_volumes(volume):
    """Construct native volume plugins; caller chooses a Mitsuba variant."""
    return {name:native_grid_volume(volume.grid,array)
            for name,array in (("sigma_t",volume.extinction),("albedo",volume.albedo))}

def load_spatial_report(report, wavelength_m):
    grid = UniformGrid(**report["grid"])
    cells = {}
    for item in report["cells"]:
        index = tuple(item["index"])
        if index in cells:
            raise ValueError(f"Duplicate optical cell {index}")
        cells[index] = [BulkOptics(**row) for row in item["coefficients"]]
    if wavelength_m not in {row["wavelength_m"] for row in report["material"]}:
        raise ValueError("Requested wavelength absent from material spectrum")
    return make_volume(grid,wavelength_m,cells)

def medium(volume, phase):
    """Construct upstream heterogeneous medium with an explicit phase function.

    The phase is a separate model assumption; coefficients alone do not
    determine angular scattering. The caller must justify the supplied phase.
    """
    import mitsuba as mi
    if not isinstance(phase,dict) or "type" not in phase:
        raise ValueError("Provide an explicit Mitsuba phase function")
    return mi.load_dict({"type":"heterogeneous",**mitsuba_volumes(volume),"phase":phase})
