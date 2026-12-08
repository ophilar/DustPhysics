"""Native ADDA geometry and angle-resolved output contract.

ADDA retains ownership of electromagnetic interactions and geometry generation.
Raw Mueller matrices keep ADDA's native convention and scale; no implicit
conversion to a scattering-plane convention from a different solver.
"""
from dataclasses import dataclass
from math import isfinite
from .scattering import SphereCase, run_adda, read_adda_efficiencies

@dataclass(frozen=True)
class AxisymmetricGeometry:
    kind: str
    ratio: float

    def __post_init__(self):
        if self.kind not in ("ellipsoid","bisphere"):
            raise ValueError("Supported geometry: ellipsoid or bisphere")
        if not isfinite(self.ratio) or self.ratio<=0:
            raise ValueError("Require positive finite geometry ratio")
        if self.kind=="bisphere" and self.ratio<1:
            raise ValueError("This benchmark uses non-overlapping identical spheres")

    def adda_shape(self):
        # Axis of symmetry and incident propagation both +z.
        if self.kind=="ellipsoid":
            return ("ellipsoid","1",str(self.ratio))
        return ("bisphere",str(self.ratio))

def read_mueller(path):
    import numpy as np
    expected = ["theta"]+[f"s{i}{j}" for i in range(1,5) for j in range(1,5)]
    with path.open() as f:
        if f.readline().split()!=expected:
            raise ValueError("Unexpected ADDA Mueller header")
        data = np.loadtxt(f,ndmin=2)
    if data.shape[1]!=17 or len(data)<2 or not np.all(np.isfinite(data)):
        raise ValueError("Invalid ADDA Mueller output")
    theta = data[:,0]
    if theta[0]!=0 or theta[-1]!=180 or np.any(np.diff(theta)<=0):
        raise ValueError("Expected a complete axisymmetric polar-angle sweep")
    matrix = data[:,1:].reshape(-1,4,4)
    if np.any(matrix[:,0,0]<0):
        raise ValueError("Negative unpolarized intensity")
    return theta,matrix

def native_geometry(case, geometry, grid, executable, directory, *, intervals,
                    residual_exponent, timeout_seconds, orientation_parameters=None):
    if type(intervals) is not int or intervals<2:
        raise ValueError("Require positive explicit angular resolution")
    shape = ("sphere",) if geometry is None else geometry.adda_shape()
    from pathlib import Path
    options=("-ntheta",str(intervals),"-scat_matr","muel")
    if orientation_parameters is None:
        options+=("-prop","0","0","1")
        cross_file="CrossSec-Y"
    else:
        parameters=Path(orientation_parameters).resolve(strict=True)
        options+=("-orient","avg",str(parameters))
        cross_file="CrossSec"
    result = run_adda(case,grid,residual_exponent,executable,directory,
                      timeout_seconds,shape=shape,options=options)
    theta,mueller = read_mueller(result/"mueller")
    if len(theta)!=intervals+1:
        raise ValueError("Unexpected native angular resolution")
    return read_adda_efficiencies(result/cross_file),theta,mueller

def normalized_intensity(theta, matrix):
    """Normalize the axisymmetric M11 angular profile over solid angle."""
    import numpy as np
    mu = np.cos(np.deg2rad(theta))[::-1]
    intensity = matrix[::-1,0,0]
    integral = 2*np.pi*np.trapezoid(intensity,mu)
    if not np.isfinite(integral) or integral<=0:
        raise ValueError("Nonpositive native integrated intensity")
    return mu,intensity/integral
