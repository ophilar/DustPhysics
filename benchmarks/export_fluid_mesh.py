"""Export a reviewed static native OpenFOAM mesh without loading flow fields."""
import argparse
from decimal import Decimal, InvalidOperation
import gzip
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from scripts.source_acquisition import checked_input_file, read_bounded_file, sha256_file
from benchmarks.foam_mass_history import read_retained_audit

MESH_FILES = ("points", "faces", "owner", "neighbour", "boundary")


def mesh_sources(case):
    """Accept only a static, reconstructed single-region native mesh."""
    case = Path(case)
    for child in case.iterdir():
        if not child.is_dir():
            continue
        try:
            time = Decimal(child.name)
        except InvalidOperation:
            continue
        if time.is_finite() and (child/"polyMesh").exists():
            raise ValueError("Time-dependent mesh is outside static replay scope")
    root = case/"constant"/"polyMesh"
    files = {}
    for name in MESH_FILES:
        candidates = [p for p in (root/name, root/(name+".gz")) if p.exists()]
        if len(candidates) != 1:
            raise ValueError(f"Require one native mesh file for {name}")
        files[name] = checked_input_file(candidates[0])
    return files


def checked_mesh_counts(log):
    """Native checkMesh may return success even when mesh checks fail."""
    if (len(re.findall(r"^\s*Mesh OK\.\s*$", log, re.M)) != 1
            or re.search(r"Failed\s+\d+\s+mesh checks|FOAM FATAL", log)):
        raise ValueError("Require a successful native checkMesh audit")
    counts = {}
    for name in ("cells", "points"):
        values = re.findall(rf"^\s*{name}:\s*(\d+)\s*$", log, re.M)
        if len(values) != 1 or int(values[0]) < 1:
            raise ValueError(f"Require one positive audited {name} count")
        counts[name] = int(values[0])
    return counts


def check_mesh_count_budget(counts, *, max_cells, max_points):
    """Apply the same audited count limits before either native mesh read."""
    if any(type(n) is not int or n < 1 for n in (max_cells,max_points)):
        raise ValueError("Require positive mesh resource budgets")
    if any(type(counts.get(name)) is not int or not 0 < counts[name] <= limit
           for name,limit in (("cells",max_cells),("points",max_points))):
        raise ValueError("Audited mesh count budget exceeded")


def read_static_mesh(files, counts, *, max_source_bytes, max_cells, max_points):
    """Stage only original topology files; read a single internal VTK block.

    The byte budget includes decompressed staged mesh bytes. No solution,
    boundary-field or Lagrangian array is loaded. Count parity is a conversion
    check, not a proof that VTK coordinates exactly equal native scalars.
    """
    import vtk
    if type(max_source_bytes) is not int or max_source_bytes < 1:
        raise ValueError("Require positive mesh resource budgets")
    check_mesh_count_budget(counts,max_cells=max_cells,max_points=max_points)
    if set(files) != set(MESH_FILES):
        raise ValueError("Require complete native mesh topology")
    if sum(p.stat().st_size for p in files.values()) > max_source_bytes:
        raise ValueError("Native mesh source byte budget exceeded")
    with TemporaryDirectory(prefix="dustphysics-mesh-") as tmp:
        root = Path(tmp)
        mesh_dir = root/"constant"/"polyMesh"
        mesh_dir.mkdir(parents=True)
        remaining = max_source_bytes
        for name, path in files.items():
            opener = gzip.open if path.suffix == ".gz" else open
            with opener(path, "rb") as source, (mesh_dir/name).open("xb") as dest:
                while chunk := source.read(min(1024**2, remaining+1)):
                    remaining -= len(chunk)
                    if remaining < 0:
                        raise ValueError("Native mesh decompressed byte budget exceeded")
                    dest.write(chunk)
        # One empty numeric directory supplies a reader time for static topology.
        (root/"1").mkdir()
        marker = root/"case.foam"
        marker.touch()
        reader = vtk.vtkOpenFOAMReader()
        errors = []
        reader.AddObserver("ErrorEvent", lambda *_: errors.append(True))
        reader.SetFileName(str(marker))
        reader.UpdateInformation()
        reader.DisableAllCellArrays()
        reader.DisableAllPointArrays()
        reader.DisableAllLagrangianArrays()
        reader.DisableAllPatchArrays()
        reader.SetPatchArrayStatus("internalMesh", 1)
        reader.UpdateTimeStep(1.)
        result = reader.GetOutput()
        if errors or reader.GetErrorCode() or result.GetNumberOfBlocks() != 1:
            raise ValueError("Native VTK internal mesh conversion failed")
        block = result.GetBlock(0)
        if (not isinstance(block, vtk.vtkUnstructuredGrid)
                or result.GetMetaData(0).Get(vtk.vtkCompositeDataSet.NAME()) != "internalMesh"
                or block.GetNumberOfCells() != counts["cells"]
                or block.GetNumberOfPoints() != counts["points"]):
            raise ValueError("VTK topology counts disagree with native mesh audit")
        mesh = vtk.vtkUnstructuredGrid()
        mesh.ShallowCopy(block)
    return mesh


def export(case, output, *, max_source_bytes, max_vtu_bytes, max_cells, max_points,
           check_timeout_s):
    """Run the native audit on the dust case, then publish create-only evidence."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    import numpy as np
    case, output = Path(case).resolve(strict=True), Path(output)
    if output.exists():
        raise FileExistsError(output)
    limits = (max_source_bytes,max_vtu_bytes,max_cells,max_points,check_timeout_s)
    if any(type(n) is not int or n < 1 for n in limits):
        raise ValueError("Require positive mesh resource limits")
    binary = Path(os.environ["FOAM_APPBIN"])/"checkMesh"
    if not binary.is_file() or not os.access(binary, os.X_OK):
        raise ValueError("Load the reviewed native OpenFOAM environment first")
    files = mesh_sources(case)
    if sum(p.stat().st_size for p in files.values()) > max_source_bytes:
        raise ValueError("Native mesh source byte budget exceeded")
    source_digests = {name: sha256_file(path) for name,path in files.items()}
    log_digest = sha256_file(case/"log.foamRun")
    audit_path = case/"mass-audit.json"
    _, audit_digest = read_retained_audit(audit_path,native_log_sha256=log_digest)
    with TemporaryDirectory(prefix="dustphysics-mesh-audit-") as tmp:
        scratch = Path(tmp)
        log = scratch/"checkMesh.log"
        with log.open("xb") as stream:
            subprocess.run([str(binary),"-case",str(case),"-latestTime","-allTopology","-allGeometry"],
                           stdout=stream,stderr=subprocess.STDOUT,timeout=check_timeout_s,check=True)
        counts = checked_mesh_counts(read_bounded_file(log,max_bytes=16*1024**2).decode("utf-8"))
        mesh = read_static_mesh(files,counts,max_source_bytes=max_source_bytes,
                                max_cells=max_cells,max_points=max_points)
        if not np.isfinite(vtk_to_numpy(mesh.GetPoints().GetData())).all():
            raise ValueError("Nonfinite converted mesh coordinates")
        vtu = scratch/"fluid-mesh.vtu"
        writer = vtk.vtkXMLUnstructuredGridWriter()
        writer.SetFileName(str(vtu))
        writer.SetInputData(mesh)
        if writer.Write() != 1 or writer.GetErrorCode():
            raise ValueError("VTK mesh export failed")
        if not 0 < vtu.stat().st_size <= max_vtu_bytes:
            raise ValueError("Exported mesh byte budget exceeded")
        if (mesh_sources(case) != files or {name:sha256_file(path) for name,path in files.items()} != source_digests
                or sha256_file(case/"log.foamRun") != log_digest or sha256_file(audit_path) != audit_digest):
            raise ValueError("Native mesh or replay evidence changed during export")
        receipt = dict(schema="dustphysics-native-mesh-v1",mesh_sha256=sha256_file(vtu),
            native_log_sha256=log_digest,mass_audit_sha256=audit_digest,
            native_mesh_sha256=source_digests,check_mesh_sha256=sha256_file(log),
            counts=counts,coordinate_type=mesh.GetPoints().GetData().GetDataTypeAsString(),
            vtk_version=vtk.vtkVersion.GetVTKVersion(),
            scope="native static mesh audit and VTK count parity; reconstruction geometry admission remains separate")
        # Stage in the target parent so a failed publication leaves no final directory.
        if output.exists():
            raise FileExistsError(output)
        import shutil
        with TemporaryDirectory(prefix=".mesh-export-",dir=output.parent) as stage:
            target = Path(stage)/"evidence"
            target.mkdir()
            shutil.copyfile(vtu,target/vtu.name)
            shutil.copyfile(log,target/log.name)
            (target/"mesh-audit.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
            # Reserve the final name create-only. Move files only after all checks.
            output.mkdir()
            try:
                for name in (vtu.name,log.name,"mesh-audit.json"):
                    (target/name).replace(output/name)
            except BaseException:
                shutil.rmtree(output)
                raise
    return receipt


def verify_exported_mesh(directory, *, mesh_sha256, native_log_sha256,
                         mass_audit_sha256, max_mesh_file_bytes):
    """Verify the complete exported evidence before replay consumes its VTU."""
    from hashlib import sha256
    directory = Path(directory)
    raw = read_bounded_file(directory/"mesh-audit.json", max_bytes=1024**2)
    receipt = json.loads(raw)
    expected = dict(schema="dustphysics-native-mesh-v1", mesh_sha256=mesh_sha256,
                    native_log_sha256=native_log_sha256, mass_audit_sha256=mass_audit_sha256)
    if any(receipt.get(k) != v for k,v in expected.items()):
        raise ValueError("Mesh export audit disagrees with reviewed replay identity")
    if (set(receipt.get("native_mesh_sha256", {})) != set(MESH_FILES)
            or any(not isinstance(v,str) or not re.fullmatch(r"[a-f0-9]{64}",v)
                   for v in receipt["native_mesh_sha256"].values())):
        raise ValueError("Invalid native topology digest inventory")
    log = read_bounded_file(directory/"checkMesh.log", max_bytes=16*1024**2)
    if (sha256(log).hexdigest() != receipt.get("check_mesh_sha256")
            or checked_mesh_counts(log.decode("utf-8")) != receipt.get("counts")):
        raise ValueError("Native mesh audit log disagrees with export receipt")
    mesh = checked_input_file(directory/"fluid-mesh.vtu", max_bytes=max_mesh_file_bytes)
    if sha256_file(mesh) != mesh_sha256:
        raise ValueError("Exported mesh digest mismatch")
    return mesh, receipt, sha256(raw).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("case","output"):
        parser.add_argument("--"+name,type=Path,required=True)
    for name in ("max-source-bytes","max-vtu-bytes","max-cells","max-points","check-timeout-s"):
        parser.add_argument("--"+name,type=int,required=True)
    print(json.dumps(export(**vars(parser.parse_args())),allow_nan=False))


if __name__ == "__main__":
    main()
