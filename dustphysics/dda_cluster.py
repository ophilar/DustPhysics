"""Generate explicitly spaced voxel geometry for native ADDA.

No Maxwell equations are solved here. Every voxel is assigned by sphere-center
membership on a common cubic lattice. Physical lattice spacing is fixed,
rather than rescaling the target to match the intended material volume.
"""
from math import isfinite,pi
from .cluster_reference import _geometry,sphere_cases
from .scattering import run_adda,read_adda_cross_sections

def write_cluster_geometry(path, constituent, centers_m, spacing_m, *, max_voxels,max_box_voxels):
    import numpy as np
    cases=sphere_cases(constituent,len(centers_m))
    centers,_=_geometry(cases,centers_m,len(centers_m)*(len(centers_m)-1)//2)
    materials=tuple(dict.fromkeys((c.n,c.k) for c in cases))
    domains={m:i+1 for i,m in enumerate(materials)}
    if not isfinite(spacing_m) or spacing_m<=0 or spacing_m>min(c.radius_m for c in cases):
        raise ValueError("Require positive spacing no larger than sphere radius")
    if type(max_voxels) is not int or max_voxels<1 or type(max_box_voxels) is not int or max_box_voxels<1:
        raise ValueError("Require positive geometry budgets")
    centers=(centers-centers.min(axis=0))/spacing_m
    radii=np.asarray([c.radius_m/spacing_m for c in cases])
    from math import prod
    bounds=np.ceil((centers+radii[:,None]).max(axis=0))-np.floor((centers-radii[:,None]).min(axis=0))+1
    if prod(map(int,bounds))>max_box_voxels:
        raise ValueError("Bounding lattice budget exceeded")
    voxels={}
    for center,radius,case in zip(centers,radii,cases):
        domain=domains[(case.n,case.k)]
        axes=[np.arange(int(np.ceil(c-radius)),int(np.floor(c+radius))+1) for c in center]
        if prod(map(len,axes))>max_box_voxels:
            raise ValueError("Local lattice budget exceeded")
        xyz=np.stack(np.meshgrid(*axes,indexing="ij"),axis=-1).reshape(-1,3)
        inside=xyz[np.sum((xyz-center)**2,axis=1)<=radius**2]
        for voxel in map(tuple,inside.tolist()):
            if voxel in voxels and voxels[voxel]!=domain:
                raise ValueError("Ambiguous voxel at mixed-material contact")
            voxels[voxel]=domain
        if len(voxels)>max_voxels:
            raise ValueError("Occupied voxel budget exceeded")
    if not voxels:
        raise ValueError("Empty voxel geometry")
    origin=np.min(np.asarray(list(voxels)),axis=0)
    with path.open("x") as stream:
        if len(materials)>1:
            stream.write(f"Nmat={len(materials)}\n")
        for (x,y,z),domain in sorted(voxels.items()):
            suffix=f" {domain}" if len(materials)>1 else ""
            stream.write(f"{x-origin[0]} {y-origin[1]} {z-origin[2]}{suffix}\n")
    actual=len(voxels)*spacing_m**3
    from math import fsum
    from collections import Counter
    counts=Counter(voxels.values())
    by_material=[]
    for material,domain in domains.items():
        expected=fsum(4*pi*c.radius_m**3/3 for c in cases if (c.n,c.k)==material)
        measured=counts[domain]*spacing_m**3
        if counts[domain]==0:
            raise ValueError("Material domain has no occupied voxels")
        by_material.append({"domain":domain,"n":material[0],"k":material[1],
              "voxels":counts[domain],"intended_volume_m3":expected,"voxel_volume_m3":measured,
              "volume_relative_error":abs(measured/expected-1)})
    intended=fsum(row["intended_volume_m3"] for row in by_material)
    return {"voxels":len(voxels),"spacing_m":spacing_m,
            "voxel_volume_m3":actual,"intended_volume_m3":intended,
            "volume_relative_error":abs(actual/intended-1),"materials":by_material}

def solve_cluster(constituent,geometry_path,spacing_m,executable,directory,*,timeout_seconds,angular_input,return_polarizations=False,materials=None,absorption_roundoff_fraction=0.0):
    if not isfinite(absorption_roundoff_fraction) or not 0<=absorption_roundoff_fraction<1:
        raise ValueError("Invalid absorption roundoff budget")
    angular_input=angular_input.resolve()
    if not angular_input.is_file():
        raise FileNotFoundError(angular_input)
    result=run_adda(constituent,None,8,executable,directory,timeout_seconds,
                    shape=("read",str(geometry_path.resolve())),dipole_spacing_m=spacing_m,materials=materials,
                    options=("-sym","no","-Csca","-alldir_inp",str(angular_input),"-scat_matr","none"))
    # Arbitrary geometry requires both orthogonal incident polarizations.
    x=read_adda_cross_sections(result/"CrossSec-X", absorption_roundoff_fraction=absorption_roundoff_fraction)
    y=read_adda_cross_sections(result/"CrossSec-Y", absorption_roundoff_fraction=absorption_roundoff_fraction)
    cross=tuple((a+b)/2 for a,b in zip(x,y))
    for e,a,s in (x,y,cross):
        if not all(isfinite(v) for v in (e,a,s)) or e<=0 or s<0 or a < -absorption_roundoff_fraction*e:
            raise ValueError("Native cross sections violate passivity budget")
    # Preserve signed native absorption in evidence, including roundoff.
    return (cross, {"X":x,"Y":y}) if return_polarizations else cross
