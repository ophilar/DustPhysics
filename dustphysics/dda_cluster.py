"""Generate explicitly spaced voxel geometry for native ADDA.

No Maxwell equations are solved here. Every voxel is assigned by sphere-center
membership on a common cubic lattice. Physical lattice spacing is fixed,
rather than rescaling the target to match the intended material volume.
"""
from math import isfinite,pi
from .cluster_reference import _geometry
from .scattering import run_adda,read_adda_cross_sections

def write_cluster_geometry(path, constituent, centers_m, spacing_m, *, max_voxels,max_box_voxels):
    import numpy as np
    centers,_=_geometry(constituent,centers_m,len(centers_m)*(len(centers_m)-1)//2)
    if not isfinite(spacing_m) or spacing_m<=0 or spacing_m>constituent.radius_m:
        raise ValueError("Require positive spacing no larger than sphere radius")
    if type(max_voxels) is not int or max_voxels<1 or type(max_box_voxels) is not int or max_box_voxels<1:
        raise ValueError("Require positive geometry budgets")
    centers=(centers-centers.min(axis=0))/spacing_m
    radius=constituent.radius_m/spacing_m
    from math import prod
    bounds=np.ceil(centers.max(axis=0)+radius)-np.floor(centers.min(axis=0)-radius)+1
    if prod(map(int,bounds))>max_box_voxels:
        raise ValueError("Bounding lattice budget exceeded")
    voxels=set()
    for center in centers:
        axes=[np.arange(int(np.ceil(c-radius)),int(np.floor(c+radius))+1) for c in center]
        if prod(map(len,axes))>max_box_voxels:
            raise ValueError("Local lattice budget exceeded")
        xyz=np.stack(np.meshgrid(*axes,indexing="ij"),axis=-1).reshape(-1,3)
        inside=xyz[np.sum((xyz-center)**2,axis=1)<=radius**2]
        voxels.update(map(tuple,inside.tolist()))
        if len(voxels)>max_voxels:
            raise ValueError("Occupied voxel budget exceeded")
    if not voxels:
        raise ValueError("Empty voxel geometry")
    origin=np.min(np.asarray(list(voxels)),axis=0)
    with path.open("x") as stream:
        for x,y,z in sorted(voxels):
            stream.write(f"{x-origin[0]} {y-origin[1]} {z-origin[2]}\n")
    actual=len(voxels)*spacing_m**3
    intended=len(centers)*4*pi*constituent.radius_m**3/3
    return {"voxels":len(voxels),"spacing_m":spacing_m,
            "voxel_volume_m3":actual,"intended_volume_m3":intended,
            "volume_relative_error":abs(actual/intended-1)}

def solve_cluster(constituent,geometry_path,spacing_m,executable,directory,*,timeout_seconds,angular_input,return_polarizations=False):
    angular_input=angular_input.resolve()
    if not angular_input.is_file():
        raise FileNotFoundError(angular_input)
    result=run_adda(constituent,None,8,executable,directory,timeout_seconds,
                    shape=("read",str(geometry_path.resolve())),dipole_spacing_m=spacing_m,
                    options=("-sym","no","-Csca","-alldir_inp",str(angular_input),"-scat_matr","none"))
    # Arbitrary geometry requires both orthogonal incident polarizations.
    x=read_adda_cross_sections(result/"CrossSec-X")
    y=read_adda_cross_sections(result/"CrossSec-Y")
    cross=tuple((a+b)/2 for a,b in zip(x,y))
    if not all(isfinite(v) and v>=0 for v in (*x,*y,*cross)):
        raise ValueError("Nonphysical integrated cross sections")
    return (cross, {"X":x,"Y":y}) if return_polarizations else cross
