"""One audited, wavelength-independent reconstructed population field per snapshot."""
from dataclasses import asdict
from math import fsum, isfinite, isclose, pi
from pathlib import Path
import json
from time import perf_counter

from dustphysics.reconstruction import (select_hierarchy, neighbor_bandwidths,
    dyadic_groups, population_key, solid_weight)


def population_fields(grid, leaves, thermal):
    """Validate disjoint populations; derive optical counts and solid volumes."""
    if type(thermal) is not bool:
        raise ValueError("Require explicit thermal population mode")
    dyadic_groups(grid, leaves)
    counts, volumes = {}, {}
    for key,row in leaves.items():
        sizes={}
        for population,number in row.items():
            if thermal:
                if not isinstance(population,tuple) or len(population)!=2:
                    raise ValueError("Invalid thermal population key")
                d,t=population
                if not isfinite(t) or t<=0:
                    raise ValueError("Invalid parcel temperature")
            else:
                d=population
            if not isfinite(d) or d<=0 or not isfinite(number) or number<0:
                raise ValueError("Invalid reconstructed population")
            sizes.setdefault(d,[]).append(number)
        counts[key]={d:fsum(values) for d,values in sizes.items()}
        volumes[key]=fsum(pi/6*number*solid_weight(population,thermal)
                          for population,number in row.items())
        if not isfinite(volumes[key]) or not 0<=volumes[key]<grid.cell_volume_m3*8**key[0]:
            raise ValueError("Unphysical reconstructed solid fraction")
    return counts,volumes


def verify_population_conservation(parcels,leaves,thermal):
    """Compare every represented population with the audited parcel input."""
    before,after={},{}
    for p in parcels:
        key=population_key(p,thermal)
        if p.multiplicity:
            before.setdefault(key,[]).append(p.multiplicity)
    for row in leaves.values():
        for key,n in row.items():
            if n:
                after.setdefault(key,[]).append(n)
    if set(before)!=set(after) or any(not isclose(fsum(before[k]),fsum(after[k]),rel_tol=1e-12,abs_tol=0.) for k in before):
        raise ArithmeticError("Reconstruction population conservation failed")

def hierarchy_transfer_limit(parcels, budget, thermal):
    """Conservative leaf cap using the full separate-field native transfer.

    Every distinct diameter could scatter; a binary blend of N components
    uses N-1 weight volumes. The optical fields are extinction and albedo,
    plus collision-source radiance for thermal acquisition.
    """
    if type(budget) is not int or budget<1:
        raise ValueError("Require positive sparse transfer budget")
    sizes={p.diameter_m for p in parcels if p.multiplicity}
    bytes_per_leaf=24*(2+int(thermal)+max(0,len(sizes)-1))
    cap=budget//bytes_per_leaf
    if cap<1:
        raise ValueError("Sparse transfer budget cannot hold one conservative leaf")
    return cap,bytes_per_leaf


def prepare_field(parcels, grid, *, geometry, spec, thermal, transfer_budget=None):
    """Select a field once, retain exact population identity, audit conservation."""
    start=perf_counter()
    from itertools import islice
    cap=spec['max_parcels']
    if type(cap) is not int or cap<1:
        raise ValueError("Require positive parcel budget")
    parcels=tuple(islice(parcels,cap+1))
    if len(parcels)>cap:
        raise ValueError("Parcel budget exceeded")
    bandwidth_spec=spec['bandwidth']
    if set(bandwidth_spec)=={'fixed_half_width_m'}:
        width=tuple(bandwidth_spec['fixed_half_width_m'])
        if len(width)!=3 or any(not isfinite(h) or h<=0 for h in width):
            raise ValueError("Require positive XYZ half-widths")
        bandwidth=lambda p:width
    elif set(bandwidth_spec)=={'neighbors','min_width_m','max_width_m'}:
        widths=neighbor_bandwidths(parcels,max_parcels=cap,**bandwidth_spec)
        bandwidth=lambda p:widths[p.diameter_m,p.position_m]
    else:
        raise ValueError("Specify fixed or neighbor bandwidth, not both")
    options={key:spec[key] for key in ('method','max_level','relative_volume_l1',
        'max_parcels','max_contributions','max_leaves','max_population_entries')}
    transfer_limit=None
    if transfer_budget is not None:
        cap,bytes_per_leaf=hierarchy_transfer_limit(parcels,transfer_budget,thermal)
        if type(options["max_leaves"]) is not int or options["max_leaves"]<1:
            raise ValueError("Require positive hierarchy leaf budget")
        options["max_leaves"]=min(options["max_leaves"],cap)
        transfer_limit={"budget_bytes":transfer_budget,"conservative_bytes_per_leaf":bytes_per_leaf,
                        "effective_max_leaves":options["max_leaves"]}
    leaves,receipt=select_hierarchy(parcels,grid,bandwidth=bandwidth,
        admit_support=geometry.admit_support,admit_cell=geometry.admit_cell,
        preserve_temperature=thermal,**options)
    counts,volumes=population_fields(grid,leaves,thermal)
    verify_population_conservation(parcels,leaves,thermal)
    receipt.update(preparation_seconds=perf_counter()-start,geometry_queries=geometry.queries,
                   solid_volume_m3=fsum(volumes.values()),thermal=thermal,
                   transfer_limit=transfer_limit)
    return leaves,counts,volumes,receipt


def prepare_audited_field(bins, grid, spec, mesh_path, *, inventory, mass_audit_sha256,
                          native_log_sha256, thermal, transfer_budget=None):
    """Explicit caller-reviewed mesh identity; no inferred fluid geometry."""
    from dustphysics.fluid_geometry import FluidMeshAdmission
    from scripts.source_acquisition import sha256_file
    import vtk
    mesh_path=Path(mesh_path)
    limit=spec['max_mesh_file_bytes']
    mesh_audit=None
    mesh_audit_digest=None
    if mesh_path.is_dir():
        from benchmarks.export_fluid_mesh import check_mesh_count_budget, verify_exported_mesh
        mesh_path,mesh_audit,mesh_audit_digest=verify_exported_mesh(
            mesh_path,mesh_sha256=spec['mesh_sha256'],native_log_sha256=native_log_sha256,
            mass_audit_sha256=mass_audit_sha256,max_mesh_file_bytes=limit)
        check_mesh_count_budget(mesh_audit['counts'],
            max_cells=spec['geometry']['max_cells'],max_points=spec['geometry']['max_points'])
    if type(limit) is not int or not 0<mesh_path.stat().st_size<=limit:
        raise ValueError("Native mesh file budget exceeded")
    if (spec['native_log_sha256']!=native_log_sha256 or
            spec['mesh_sha256']!=sha256_file(mesh_path)):
        raise ValueError("Mesh evidence identity differs from reviewed native replay")
    if mesh_path.suffix=='.vtu':
        reader=vtk.vtkXMLUnstructuredGridReader()
    elif mesh_path.suffix=='.vtk':
        reader=vtk.vtkUnstructuredGridReader()
    else:
        raise ValueError("Require audited native .vtu or .vtk fluid mesh")
    reader.SetFileName(str(mesh_path))
    reader.Update()
    if reader.GetErrorCode()!=0 or sha256_file(mesh_path)!=spec['mesh_sha256']:
        raise ValueError("Native fluid mesh read failed or changed")
    mesh=reader.GetOutput()
    if mesh_audit is not None and mesh_audit['counts']!={
            'cells':mesh.GetNumberOfCells(),'points':mesh.GetNumberOfPoints()}:
        raise ValueError("Readback mesh counts disagree with native audit")
    geometry=FluidMeshAdmission(mesh,grid,**spec['geometry'])
    leaves,counts,volumes,receipt=prepare_field((p for row in bins.cells.values() for p in row),
                                               grid,geometry=geometry,spec=spec,thermal=thermal,
                                               transfer_budget=transfer_budget)
    receipt['mesh_audit_sha256']=mesh_audit_digest
    payload=dict(schema='dustphysics-hierarchy-v1',grid=asdict(grid),inventory=inventory,
                 mass_audit_sha256=mass_audit_sha256,mesh_sha256=spec['mesh_sha256'],
                 native_log_sha256=native_log_sha256,thermal=thermal,settings=spec,selection=receipt,
                 leaves=[dict(level=level,cell=cell,populations=[[key,n] for key,n in sorted(row.items())])
                         for (level,cell),row in sorted(leaves.items())])
    return dict(leaves=leaves,counts=counts,volumes=volumes,payload=payload)


def persist_field(field, directory):
    """One create-only population archive shared by every spectral acquisition."""
    from scripts.source_acquisition import sha256_file
    directory=Path(directory)
    directory.mkdir(parents=True,exist_ok=True)
    payload=field['payload']
    import os
    import re
    snapshot=payload['inventory']['snapshot_sha256']
    if not re.fullmatch(r'[a-f0-9]{64}',snapshot):
        raise ValueError("Invalid audited snapshot digest")
    path=directory/(snapshot+'.json')
    partial=path.with_suffix('.partial')
    stream=partial.open('x')
    try:
        with stream:
            json.dump(payload,stream,allow_nan=False,separators=(',',':'))
            stream.flush()
            os.fsync(stream.fileno())
        os.link(partial,path)
    finally:
        partial.unlink()
    field['receipt']=field_receipt(payload,sha256_file(path))
    return field


def field_receipt(payload,digest):
    receipt={k:payload[k] for k in ('schema','mesh_sha256','native_log_sha256','thermal','selection')}
    receipt['field_sha256']=digest
    return receipt


def read_field(path, grid, inventory, audit_digest, *, max_bytes, expected_sha256=None):
    """Load the exact replay field, optionally pinned to a reviewed digest."""
    from hashlib import sha256
    from scripts.source_acquisition import read_bounded_file
    raw=read_bounded_file(path,max_bytes=max_bytes)
    digest=sha256(raw).hexdigest()
    if expected_sha256 is not None and digest!=expected_sha256:
        raise ValueError("Reconstruction archive digest mismatch")
    payload=json.loads(raw)
    expected_grid=json.loads(json.dumps(asdict(grid)))
    if (payload['schema']!='dustphysics-hierarchy-v1' or payload['grid']!=expected_grid
            or payload['inventory']!=inventory or payload['mass_audit_sha256']!=audit_digest):
        raise ValueError("Hierarchy evidence does not match audited frame/grid")
    thermal=payload['thermal']
    if type(thermal) is not bool:
        raise ValueError("Invalid archived thermal population mode")
    leaves={}
    for leaf in payload['leaves']:
        key=leaf['level'],tuple(leaf['cell'])
        if key in leaves:
            raise ValueError("Duplicate hierarchy leaf")
        row={}
        for population,n in leaf['populations']:
            population=tuple(population) if thermal else population
            if population in row:
                raise ValueError("Duplicate hierarchy population")
            row[population]=n
        leaves[key]=row
    counts,volumes=population_fields(grid,leaves,thermal)
    if not isclose(fsum(volumes.values()),payload['selection']['solid_volume_m3'],rel_tol=1e-12,abs_tol=0.):
        raise ValueError("Hierarchy preview volume disagrees with replay receipt")
    return dict(leaves=leaves,counts=counts,volumes=volumes,payload=payload,
                receipt=field_receipt(payload,digest))


def read_audited_field(path, grid, inventory, audit_digest, *, parcels,
                       native_log_sha256, max_bytes, expected_sha256=None, thermal=None):
    """One source-population admission for both replay and visualization."""
    field=read_field(path,grid,inventory,audit_digest,max_bytes=max_bytes,
                     expected_sha256=expected_sha256)
    stored_thermal=field['payload']['thermal']
    if (field['payload']['native_log_sha256']!=native_log_sha256
            or (thermal is not None and stored_thermal!=thermal)):
        raise ValueError("Reused hierarchy differs from native replay identity")
    verify_population_conservation(parcels,field['leaves'],stored_thermal)
    return field
