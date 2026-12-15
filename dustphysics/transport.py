"""Mitsuba volume interface for scalar monochromatic independent scattering.

A single physical wavelength is represented as an achromatic scalar channel,
not as RGB color or an approximation to a spectral sensor. Grid cells use
nearest-neighbor interpolation to preserve piecewise-constant coefficients.
"""
from dataclasses import dataclass
from math import isfinite, prod
from .coupling import UniformGrid, BulkOptics

@dataclass(frozen=True)
class OpticalVolume:
    grid: UniformGrid
    wavelength_m: float
    extinction: object
    albedo: object

MAX_OPTICAL_VOLUME_BYTES = 512 * 1024**2

def native_float32(value, *, quantity):
    """Reject loss of a nonzero optical component in native storage."""
    import numpy as np
    data=np.asarray(value,dtype=np.float64)
    if not np.isfinite(data).all() or np.any(np.abs(data)>np.finfo(np.float32).max):
        raise ValueError(f"{quantity} outside native float32 range")
    with np.errstate(under="ignore"):
        stored=data.astype(np.float32)
    if np.any((data!=0)&(stored==0)):
        raise ValueError(f"{quantity} underflows native float32 storage")
    return stored


def native_fraction(value, *, quantity):
    """Keep a nonzero mixture weight and its complement representable."""
    import numpy as np
    data=np.asarray(value,dtype=np.float64)
    if np.any((data<0)|(data>1)):
        raise ValueError(f"{quantity} outside unit interval")
    stored=native_float32(data,quantity=quantity)
    if np.any((data<1)&(stored==1)):
        raise ValueError(f"{quantity} loses its complement in native float32")
    return stored


def optical_coefficients(rows,wavelength_m):
    """Resolve exactly one wavelength and enforce the passive optical contract."""
    from math import isclose
    matches=[row for row in rows if row.wavelength_m==wavelength_m]
    if len(matches)!=1:
        raise ValueError("Missing or duplicate optical wavelength")
    row=matches[0]
    e,a,s=row.extinction_m_inv,row.absorption_m_inv,row.scattering_m_inv
    if not all(isfinite(v) and v>=0 for v in (e,a,s)):
        raise ValueError("Nonphysical optical coefficients")
    if not isclose(e,a+s,rel_tol=1e-12,abs_tol=0.):
        raise ValueError("Optical balance violated")
    return e,a,s


def native_optical_values(rows, wavelength_m):
    e,a,s = optical_coefficients(rows,wavelength_m)
    return (native_float32(e,quantity="Extinction"),
            native_fraction(s/e if e else 0,quantity="Single-scattering albedo"))


def make_volume(grid, wavelength_m, cells, *, max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES):
    import numpy as np
    if not isfinite(wavelength_m) or wavelength_m <= 0:
        raise ValueError("Wavelength must be finite and positive")
    # Mitsuba volume arrays are (z, y, x, channel).
    shape = tuple(reversed(grid.shape))+(1,)
    required = prod(grid.shape) * 2 * np.dtype(np.float32).itemsize
    if type(max_volume_bytes) is not int or max_volume_bytes <= 0 or required > max_volume_bytes:
        raise ValueError("Dense optical volume budget exceeded")
    extinction = np.zeros(shape,dtype=np.float32)
    albedo = np.zeros(shape,dtype=np.float32)
    for index, rows in cells.items():
        if len(index) != 3 or not all(type(i) is int and 0 <= i < n for i,n in zip(index,grid.shape)):
            raise ValueError(f"Invalid optical cell: {index}")
        zyx = tuple(reversed(index))+(0,)
        extinction[zyx],albedo[zyx] = native_optical_values(rows,wavelength_m)
    return OpticalVolume(grid,wavelength_m,extinction,albedo)

@dataclass(frozen=True)
class PackedOpticalVolume:
    """Sparse scalar coefficient payload, awaiting a native sparse backend."""
    grid: UniformGrid
    wavelength_m: float
    index: object
    extinction: object
    albedo: object

    @property
    def nbytes(self):
        return self.index.nbytes+self.extinction.nbytes+self.albedo.nbytes


def make_packed_volume(grid, wavelength_m, cells, *, max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES):
    """Pack disjoint dyadic coefficients with the dense path's float32 contract.

    Missing leaves represent vacuum. Budget covers persistent transferable
    arrays, not Python construction overhead or native device allocations.
    """
    import numpy as np
    from .reconstruction import PackedDyadicIndex
    if not isfinite(wavelength_m) or wavelength_m <= 0:
        raise ValueError("Wavelength must be finite and positive")
    payload_bytes = len(cells)*2*np.dtype(np.float32).itemsize
    if type(max_volume_bytes) is not int or max_volume_bytes <= payload_bytes:
        raise ValueError("Packed optical volume budget exceeded")
    index = PackedDyadicIndex(grid,cells,max_bytes=max_volume_bytes-payload_bytes)
    extinction = np.empty(len(cells),dtype=np.float32)
    albedo = np.empty(len(cells),dtype=np.float32)
    for row,key in enumerate(index.ordered_leaves()):
        extinction[row],albedo[row] = native_optical_values(cells[key],wavelength_m)
    extinction.flags.writeable = False
    albedo.flags.writeable = False
    return PackedOpticalVolume(grid,wavelength_m,index,extinction,albedo)


def packed_majorant_grid(volume, resolution, *, max_bytes, max_overlaps):
    """Conservative coarse extinction maxima over closed normalized boxes.

    Integer overlap predicates include touching boundaries. The result is
    (z,y,x,1) float32; a zero minorant is always conservative. This is a
    host reference, not a native tracking admission or floating-point
    world-transform certificate. Neither the fine field nor a ray is sampled.
    """
    import numpy as np
    resolution = tuple(resolution)
    if len(resolution) != 3 or any(type(n) is not int or n < 1 for n in resolution):
        raise ValueError("Require positive XYZ majorant resolution")
    if type(max_bytes) is not int or max_bytes < 4*prod(resolution):
        raise ValueError("Majorant array byte budget exceeded")
    if type(max_overlaps) is not int or max_overlaps < 1:
        raise ValueError("Require positive majorant overlap budget")
    if tuple(volume.grid.shape) != volume.index.shape:
        raise ValueError("Packed index belongs to a different grid shape")
    values = volume.extinction
    if values.shape != (len(volume.index.keys),) or values.dtype != np.float32 or not np.all(np.isfinite(values) & (values >= 0)):
        raise ValueError("Invalid packed extinction field")
    result = np.zeros(tuple(reversed(resolution))+(1,), dtype=np.float32)
    used = 0
    for (level, cell), value in zip(volume.index.ordered_leaves(), values):
        if value == 0:
            continue
        scale = 2**level
        bounds = [(max(0,(i*scale*r-1)//n), min(r-1,((i+1)*scale*r)//n))
                  for i,r,n in zip(cell,resolution,volume.index.shape)]
        used += prod(hi-lo+1 for lo,hi in bounds)
        if used > max_overlaps:
            raise ValueError("Majorant overlap budget exceeded")
        region = result[tuple(slice(lo,hi+1) for lo,hi in reversed(bounds))+(0,)]
        np.maximum(region,value,out=region)
    result.flags.writeable = False
    return result, used


def native_packed_extremum(volume, extinction, resolution, *, max_bytes, max_overlaps):
    """Experimental precomputed majorant adapter for native DDA acceptance.

    The supplied extinction plugin must be the exact immutable volume built
    from this packed field. This adapter is intentionally not selected by
    the production scene builder pending native floating-point qualification.
    """
    import mitsuba as mi
    resolution=tuple(resolution)
    # The first native experiment uses aligned binary subdivisions only.
    if len(resolution)!=3 or any(type(r) is not int or r<1 or r&(r-1)
                                or n%r for n,r in zip(volume.grid.shape,resolution)):
        raise ValueError("Require aligned power-of-two majorant resolution")
    if prod(resolution)>((2**31-1)//2):
        raise ValueError("Native tracking index budget exceeded")
    majorants,_=packed_majorant_grid(volume,resolution,max_bytes=max_bytes,
                                    max_overlaps=max_overlaps)
    return mi.load_dict({"type":"extremum_grid","volume":extinction,
                         "resolution":list(resolution),
                         "majorant_grid":mi.VolumeGrid(majorants),
                         "to_world":native_volume_transform(volume.grid)})


def sparse_transfer_rows(index, values, *, max_bytes):
    """Encode a scalar leaf field for the native dyadic volume candidate.

    One row contains the level, four exact uint16 key chunks and float32
    value. VolumeGrid is only a transfer container, not a spatial grid.
    The budget covers this transfer array, not native or transient memory.
    """
    import numpy as np
    count = len(index.keys)
    # The pinned native VolumeGrid allocates using dr::prod(ScalarVector3u).
    # Reject before allocation, even when the caller supplies a huge byte budget.
    if count > ((2**32-1)//6):
        raise ValueError("Sparse native transfer exceeds uint32 voxel indexing")
    required = max(1,count)*6*np.dtype(np.float32).itemsize
    if type(max_bytes) is not int or max_bytes < required:
        raise ValueError("Sparse transfer byte budget exceeded")
    if any(n > 2**24 for n in index.shape):
        raise ValueError("Native sparse coordinates exceed float32 integer precision")
    values = np.asarray(values)
    if values.shape != (count,) or np.any(values < 0):
        raise ValueError("Require one nonnegative scalar value per sparse leaf")
    values = native_float32(values,quantity="Sparse volume value")
    rows = np.zeros((1,max(1,count),6,1),dtype=np.float32)
    data = rows[0,:count,:,0]
    for k,level in enumerate(index.levels):
        data[index.offsets[k]:index.offsets[k+1],0] = level
    keys = index.keys.astype(np.uint64,copy=False)
    for part in range(4):
        data[:,part+1] = (keys >> (16*part)) & 65535
    data[:,5] = values
    return rows


def native_sparse_volume(grid, index, values, *, max_transfer_bytes):
    """Explicit experimental source-built plugin; no dense fallback."""
    import mitsuba as mi
    if mi.variant() is None:
        raise RuntimeError("Select a Mitsuba variant before creating volumes")
    if tuple(grid.shape) != index.shape:
        raise ValueError("Packed index belongs to a different grid shape")
    rows = sparse_transfer_rows(index,values,max_bytes=max_transfer_bytes)
    return mi.load_dict({"type":"dyadicvolume","grid":mi.VolumeGrid(rows),
                         "leaf_count":len(index.keys),"resolution":list(grid.shape),
                         "to_world":native_volume_transform(grid)})


def native_volume_transform(grid):
    import mitsuba as mi
    scale = [n*h for n,h in zip(grid.shape,grid.spacing_m)]
    return mi.ScalarTransform4f.translate(grid.origin_m) @ mi.ScalarTransform4f.scale(scale)


def native_grid_volume(grid, array):
    """One authoritative transform and reconstruction for all native volumes."""
    import mitsuba as mi
    if mi.variant() is None:
        raise RuntimeError("Select a Mitsuba variant before creating volumes")
    return mi.load_dict({"type":"gridvolume","grid":mi.VolumeGrid(array),
                         "filter_type":"nearest","raw":True,"to_world":native_volume_transform(grid)})

def mitsuba_volumes(volume, *, max_sparse_transfer_bytes=None):
    """Construct native volume plugins; caller chooses a Mitsuba variant."""
    if isinstance(volume,PackedOpticalVolume):
        if max_sparse_transfer_bytes is None:
            raise TypeError("Packed optical fields require a qualified sparse native backend")
        required = max(1,len(volume.index.keys))*24
        if type(max_sparse_transfer_bytes) is not int or 2*required>max_sparse_transfer_bytes:
            raise ValueError("Sparse optical transfer budget exceeded")
        return {name:native_sparse_volume(volume.grid,volume.index,array,max_transfer_bytes=required)
                for name,array in (("sigma_t",volume.extinction),("albedo",volume.albedo))}
    if max_sparse_transfer_bytes is not None:
        raise ValueError("Sparse transfer budget requires a packed optical field")
    return {name:native_grid_volume(volume.grid,array)
            for name,array in (("sigma_t",volume.extinction),("albedo",volume.albedo))}

def load_spatial_report(report, wavelength_m, *, max_volume_bytes=MAX_OPTICAL_VOLUME_BYTES):
    grid = UniformGrid(**report["grid"])
    cells = {}
    for item in report["cells"]:
        index = tuple(item["index"])
        if index in cells:
            raise ValueError(f"Duplicate optical cell {index}")
        cells[index] = [BulkOptics(**row) for row in item["coefficients"]]
    if wavelength_m not in {row["wavelength_m"] for row in report["material"]}:
        raise ValueError("Requested wavelength absent from material spectrum")
    return make_volume(grid,wavelength_m,cells,max_volume_bytes=max_volume_bytes)

def medium(volume, phase):
    """Construct upstream heterogeneous medium with an explicit phase function.

    The phase is a separate model assumption; coefficients alone do not
    determine angular scattering. The caller must justify the supplied phase.
    """
    import mitsuba as mi
    if not isinstance(phase,dict) or "type" not in phase:
        raise ValueError("Provide an explicit Mitsuba phase function")
    return mi.load_dict({"type":"heterogeneous",**mitsuba_volumes(volume),"phase":phase})


def sightline_segments(grid, occupied_indices, start_m, end_m):
    """Native VTK segment/voxel intersections for a finite optical sightline.

    Endpoints must be inside the explicitly modeled domain. Cells are
    half-open, including when a ray lies along a shared cell boundary.
    Return (entry parameter, exit parameter, cell index, length in m).
    This computes geometry only, not scattered radiance.
    """
    from math import dist
    from vtkmodules.vtkCommonCore import reference
    from vtkmodules.vtkCommonDataModel import vtkBox
    p, q = tuple(start_m), tuple(end_m)
    if len(p)!=3 or len(q)!=3 or not all(isfinite(x) for x in (*p,*q)):
        raise ValueError("Require finite 3D sightline endpoints")
    length = dist(p,q)
    if not isfinite(length) or length<=0:
        raise ValueError("Require positive sightline length")
    for point in (p,q):
        if not all(a<=x<=a+n*h for x,a,h,n in zip(point,grid.origin_m,grid.spacing_m,grid.shape)):
            raise ValueError("Sightline leaves modeled domain")
    # Share the exact half-open classification with parcel deposition on
    # stationary axes. VTK remains authoritative for native intersections.
    stationary={axis:grid.axis_index(axis,x) for axis,(x,y) in enumerate(zip(p,q)) if x==y}
    segments=[]
    for index in occupied_indices:
        if len(index)!=3 or not all(type(i) is int and 0<=i<n for i,n in zip(index,grid.shape)):
            raise ValueError("Invalid occupied cell")
        bounds=tuple(v for a,h,i in zip(grid.origin_m,grid.spacing_m,index)
                     for v in (a+i*h,a+(i+1)*h))
        if any(index[axis]!=cell for axis,cell in stationary.items()):
            continue
        t0,t1=reference(0.),reference(0.)
        plane0,plane1=reference(0),reference(0)
        x0,x1=[0.,0.,0.],[0.,0.,0.]
        if vtkBox.IntersectWithLine(bounds,p,q,t0,t1,x0,x1,plane0,plane1):
            a,b=float(t0),float(t1)
            if not 0<=a<=b<=1:
                raise ArithmeticError("Invalid native segment parameters")
            if b>a:
                segments.append((a,b,index,(b-a)*length))
    segments.sort()
    if any(b>c+1e-12 for (_,b,_,_), (c,_,_,_) in zip(segments,segments[1:])):
        raise ArithmeticError("Overlapping cell intersections")
    return tuple(segments)


def hierarchical_sightline_segments(grid, leaves, start_m, end_m):
    """Use native VTK intersections on disjoint dyadic leaves, without expansion."""
    from .reconstruction import dyadic_groups
    groups = dyadic_groups(grid, leaves)
    if not groups:
        return sightline_segments(grid, (), start_m, end_m)
    segments = []
    for level, cells in groups.items():
        scale = 2**level
        subgrid = UniformGrid(tuple(grid.origin_m),
                              tuple(h*scale for h in grid.spacing_m),
                              tuple(n//scale for n in grid.shape))
        segments.extend((a,b,(level,index),length)
                        for a,b,index,length in sightline_segments(subgrid,cells,start_m,end_m))
    segments.sort()
    if any(b>c+1e-12 for (_,b,_,_), (c,_,_,_) in zip(segments,segments[1:])):
        raise ArithmeticError("Overlapping hierarchical cell intersections")
    return tuple(segments)


def direct_spectral_sightline(grid, cells, wavelengths_m, start_m, end_m, *,
                              temperatures_k=None, thermal_emissivity=None,
                              first_interaction=False, hierarchical=False):
    """Uncollided throughput and optional uncollided LTE dust emission.

    With hierarchical=True, cell keys are (level,index) dyadic leaves.
    With temperatures or emissivity, start_m is observer and end_m background.
    Supply either a single temperature per cell, or the summed local spectral
    emissivity j (W m^-4 sr^-1) from the same optical populations.
    Emission includes only photons reaching the observer without scattering;
    it is the exact piecewise-constant direct term, not total emitted radiance
    in a scattering medium. Spectral radiance is W m^-3 sr^-1.
    With first_interaction=True, return the physical first-flight event
    probabilities along start_m to end_m (not detected path fractions).
    """
    from math import exp, expm1, fsum, dist
    wavelengths=tuple(wavelengths_m)
    if not wavelengths or len(set(wavelengths))!=len(wavelengths) or any(not isfinite(w) or w<=0 for w in wavelengths):
        raise ValueError("Require distinct positive spectral nodes")
    if temperatures_k is not None and thermal_emissivity is not None:
        raise ValueError("Supply temperatures or emissivity, not both")
    has_thermal=temperatures_k is not None or thermal_emissivity is not None
    if thermal_emissivity is not None:
        from .thermal import collision_source_radiances
        if set(cells)!=set(thermal_emissivity):
            raise ValueError("Emissivity field must match optical cells exactly")
    if temperatures_k is not None:
        from .thermal import planck_wavelength
        if set(cells)!=set(temperatures_k):
            raise ValueError("Temperature field must match optical cells exactly")
        if any(not isfinite(t) or t<=0 for t in temperatures_k.values()):
            raise ValueError("Require positive finite cell temperature")
    if type(first_interaction) is not bool:
        raise ValueError("Require boolean first_interaction")
    if type(hierarchical) is not bool:
        raise ValueError("Require boolean hierarchical")
    intersect = hierarchical_sightline_segments if hierarchical else sightline_segments
    segments=intersect(grid,cells,start_m,end_m)
    rows=[]
    for w in wavelengths:
        collision_sources=(collision_source_radiances(cells,thermal_emissivity,w)
                           if thermal_emissivity is not None else None)
        tau_terms=[]
        emitted=0.
        first_abs=first_sca=0.
        # Integrate far-to-near to attenuate background-side sources in
        # every intervening cell, using the same native intersections.
        if has_thermal or first_interaction:
            ordered=reversed(segments)
        else:
            ordered=iter(segments)
        for _,_,index,length in ordered:
            e,a,s=optical_coefficients(cells[index],w)
            depth=e*length
            tau_terms.append(depth)
            if first_interaction and e:
                event=-expm1(-depth)
                survival=exp(-depth)
                first_abs=survival*first_abs+(a/e)*event
                first_sca=survival*first_sca+(s/e)*event
            if has_thermal and e:
                absorptance=-expm1(-depth)
                if thermal_emissivity is not None:
                    source=absorptance*collision_sources[index]
                else:
                    source=(a/e)*absorptance*planck_wavelength(w,temperatures_k[index]) if a else 0.
                emitted=exp(-depth)*emitted+source
        tau=fsum(tau_terms)
        if not isfinite(tau):
            raise ArithmeticError("Optical depth outside representable range")
        row={"wavelength_m":w,"optical_depth":tau,"direct_transmittance":exp(-tau)}
        if first_interaction:
            row.update(first_absorption_probability=first_abs,
                       first_scattering_probability=first_sca,
                       interaction_probability=-expm1(-tau))
        if has_thermal:
            if not isfinite(emitted):
                raise ArithmeticError("Direct thermal radiance outside representable range")
            row["uncollided_dust_emission_w_m3_sr"]=emitted
        rows.append(row)
    return {"distance_m":dist(start_m,end_m),
            "occupied_path_m":fsum(s[3] for s in segments),
            "crossed_cells":len(segments),"spectrum":rows}
