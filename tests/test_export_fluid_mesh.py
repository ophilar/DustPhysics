import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from benchmarks.export_fluid_mesh import checked_mesh_counts, mesh_sources, read_static_mesh


def cube_case(root):
    """One native-format hexahedron; no flow fields or OpenFOAM process."""
    mesh = root/"constant"/"polyMesh"
    mesh.mkdir(parents=True)
    def write(name, kind, body):
        (mesh/name).write_text("FoamFile\n{version 2.0; format ascii; class "+kind+"; object "+name+";}\n"+body+"\n")
    write("points","vectorField","8\n(\n(0 0 0)\n(1 0 0)\n(1 1 0)\n(0 1 0)\n(0 0 1)\n(1 0 1)\n(1 1 1)\n(0 1 1)\n)")
    write("faces","faceList","6\n(\n4(0 3 2 1)\n4(4 5 6 7)\n4(0 1 5 4)\n4(1 2 6 5)\n4(2 3 7 6)\n4(3 0 4 7)\n)")
    write("owner","labelList","6\n(0 0 0 0 0 0)")
    write("neighbour","labelList","0\n()")
    write("boundary","polyBoundaryMesh","1\n(\nwalls\n{type wall; nFaces 6; startFace 0;}\n)")
    return mesh


class ExportFluidMeshTests(unittest.TestCase):
    def test_mesh_audit_requires_explicit_success_and_unique_counts(self):
        log="Mesh stats\n    points: 8\n    cells: 1\n\nMesh OK.\n\nEnd\n"
        self.assertEqual(checked_mesh_counts(log),{"points":8,"cells":1})
        for bad in (log.replace("Mesh OK.","Failed 1 mesh checks."),log+"cells: 2\n",
                    log.replace("points: 8","points: 0"),log+"FOAM FATAL ERROR\n"):
            with self.assertRaises(ValueError):
                checked_mesh_counts(bad)

    def test_real_vtk_reads_native_topology_without_flow_fields(self):
        import vtk
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            cube_case(root)
            files = mesh_sources(root)
            mesh = read_static_mesh(files,{"cells":1,"points":8},
                                    max_source_bytes=10000,max_cells=1,max_points=8)
            self.assertEqual(mesh.GetCellType(0),vtk.VTK_HEXAHEDRON)
            self.assertEqual(mesh.GetBounds(),(0.,1.,0.,1.,0.,1.))
            self.assertEqual(mesh.GetNumberOfCells(),1)
            with self.assertRaisesRegex(ValueError,"counts disagree"):
                read_static_mesh(files,{"cells":2,"points":8},
                                 max_source_bytes=10000,max_cells=2,max_points=8)
            with self.assertRaisesRegex(ValueError,"count budget"):
                read_static_mesh(files,{"cells":1,"points":8},
                                 max_source_bytes=10000,max_cells=1,max_points=7)

    def test_static_mesh_and_decompressed_budget(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            mesh = cube_case(root)
            points = mesh/"points"
            raw = points.read_bytes()+b"\n"*10000
            (mesh/"points.gz").write_bytes(gzip.compress(raw))
            with self.assertRaisesRegex(ValueError,"one native mesh file"):
                mesh_sources(root)
            points.unlink()
            files = mesh_sources(root)
            counts = {"cells":1,"points":8}
            with self.assertRaisesRegex(ValueError,"decompressed byte budget"):
                read_static_mesh(files,counts,max_source_bytes=1000,max_cells=1,max_points=8)
            self.assertEqual(read_static_mesh(files,counts,max_source_bytes=20000,
                max_cells=1,max_points=8).GetNumberOfPoints(),8)
            (root/"2"/"polyMesh").mkdir(parents=True)
            with self.assertRaisesRegex(ValueError,"Time-dependent mesh"):
                mesh_sources(root)

    def test_export_receipt_round_trip_and_failed_audit_leaves_no_output(self):
        import json
        import os
        from unittest.mock import patch
        import vtk
        from benchmarks.export_fluid_mesh import export
        from scripts.source_acquisition import sha256_file
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = root/"case"
            cube_case(case)
            native = case/"log.foamRun"
            native.write_text("synthetic replay fixture\n")
            audit = case/"mass-audit.json"
            audit.write_text(json.dumps({"passed":True,
                "scope":"vehicle retained-stick inventory, rounded native log counters",
                "source_sha256":sha256_file(native)}))
            binary = root/"checkMesh"
            binary.touch()
            binary.chmod(0o700)
            opts = dict(max_source_bytes=10000,max_vtu_bytes=10000,max_cells=1,
                        max_points=8,check_timeout_s=10)
            def check(args, *, stdout, stderr, timeout, check):
                self.assertEqual(args,[str(binary),"-case",str(case),"-latestTime","-allTopology","-allGeometry"])
                self.assertEqual(timeout,10)
                self.assertTrue(check)
                stdout.write(b"points: 8\ncells: 1\nMesh OK.\n")
            with patch.dict(os.environ,{"FOAM_APPBIN":str(root)}), \
                 patch("benchmarks.export_fluid_mesh.subprocess.run",side_effect=check):
                output = root/"evidence"
                receipt = export(case,output,**opts)
                self.assertEqual(receipt,json.loads((output/"mesh-audit.json").read_text()))
                self.assertEqual(receipt["mesh_sha256"],sha256_file(output/"fluid-mesh.vtu"))
                self.assertEqual(receipt["native_log_sha256"],sha256_file(native))
                reader = vtk.vtkXMLUnstructuredGridReader()
                reader.SetFileName(str(output/"fluid-mesh.vtu"))
                reader.Update()
                self.assertEqual(reader.GetOutput().GetNumberOfCells(),1)
                with self.assertRaises(FileExistsError):
                    export(case,output,**opts)
                failed = root/"too-small"
                with self.assertRaisesRegex(ValueError,"Exported mesh byte budget"):
                    export(case,failed,**(opts|{"max_vtu_bytes":1}))
                self.assertFalse(failed.exists())
            with patch.dict(os.environ,{"FOAM_APPBIN":str(root)}), \
                 patch("benchmarks.export_fluid_mesh.subprocess.run",side_effect=lambda *a,**k:k["stdout"].write(b"Failed 1 mesh checks.\n")):
                failed = root/"bad-audit"
                with self.assertRaisesRegex(ValueError,"successful native checkMesh"):
                    export(case,failed,**opts)
                self.assertFalse(failed.exists())

    def test_export_receipt_handoff_to_real_geometry_gate(self):
        import json
        from types import SimpleNamespace
        import vtk
        from benchmarks.export_fluid_mesh import verify_exported_mesh
        from dustphysics.fluid_geometry import FluidMeshAdmission
        from scripts.source_acquisition import sha256_file
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            cube_case(root)
            files = mesh_sources(root)
            counts = {"cells":1,"points":8}
            mesh = read_static_mesh(files,counts,max_source_bytes=10000,max_cells=1,max_points=8)
            path = root/"fluid-mesh.vtu"
            writer = vtk.vtkXMLUnstructuredGridWriter()
            writer.SetFileName(str(path))
            writer.SetInputData(mesh)
            self.assertEqual(writer.Write(),1)
            log = root/"checkMesh.log"
            log.write_text("points: 8\ncells: 1\nMesh OK.\n")
            opts = dict(mesh_sha256=sha256_file(path),native_log_sha256="a"*64,
                        mass_audit_sha256="b"*64,max_mesh_file_bytes=10000)
            receipt = {k:v for k,v in opts.items() if k!="max_mesh_file_bytes"}
            receipt.update(schema="dustphysics-native-mesh-v1",counts=counts,
                           native_mesh_sha256={k:sha256_file(p) for k,p in files.items()},
                           check_mesh_sha256=sha256_file(log))
            audit = root/"mesh-audit.json"
            audit.write_text(json.dumps(receipt))
            resolved, verified, digest = verify_exported_mesh(root,**opts)
            self.assertEqual(resolved,path)
            self.assertEqual(verified,receipt)
            self.assertEqual(digest,sha256_file(audit))
            reader = vtk.vtkXMLUnstructuredGridReader()
            reader.SetFileName(str(resolved))
            reader.Update()
            grid = SimpleNamespace(origin_m=(0.,)*3,spacing_m=(.125,)*3,shape=(8,)*3)
            gate = FluidMeshAdmission(reader.GetOutput(),grid,clearance_m=1e-8,
                max_cells=1,max_points=8,max_boundary_faces=6,max_queries=4)
            self.assertTrue(gate.admit_cell(1,(1,1,1)))
            self.assertFalse(gate.admit_cell(1,(0,0,0)))
            with self.assertRaisesRegex(ValueError,"reviewed replay identity"):
                verify_exported_mesh(root,**(opts|{"mass_audit_sha256":"c"*64}))
            log.write_text("points: 8\ncells: 1\nFailed 1 mesh checks.\n")
            with self.assertRaisesRegex(ValueError,"audit log disagrees"):
                verify_exported_mesh(root,**opts)
            log.write_text("points: 8\ncells: 1\nMesh OK.\n")
            with path.open("ab") as stream:
                stream.write(b"changed")
            with self.assertRaisesRegex(ValueError,"mesh digest mismatch"):
                verify_exported_mesh(root,**opts)
