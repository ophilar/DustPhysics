import tempfile,unittest
from pathlib import Path
from dustphysics.scattering import SphereCase
from dustphysics.dda_cluster import write_cluster_geometry

class VoxelGeometryTests(unittest.TestCase):
    def test_exact_spacing_and_volume(self):
        case=SphereCase(1e-7,5.5e-7,1.5,.01)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"target.dat"
            row=write_cluster_geometry(path,case,[(0,0,0),(2.5e-7,0,0)],1.25e-8,
                                       max_voxels=10000,max_box_voxels=50000)
            self.assertLess(row["volume_relative_error"],.05)
            self.assertEqual(len(set(path.read_text().splitlines())),row["voxels"])
            with self.assertRaisesRegex(ValueError,"Bounding lattice budget"):
                write_cluster_geometry(Path(tmp)/"too-large",case,[(0,0,0),(2.5e-7,0,0)],1.25e-8,
                                       max_voxels=10000,max_box_voxels=10)

    def test_mixed_material_geometry(self):
        a=SphereCase(8e-8,5.5e-7,1.5,.01)
        b=SphereCase(1e-7,5.5e-7,1.7,.04)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"mixed.dat"
            result=write_cluster_geometry(path,[a,b],[(0,0,0),(2.5e-7,0,0)],8e-9,
                                  max_voxels=40000,max_box_voxels=100000)
            lines=path.read_text().splitlines()
            self.assertEqual(lines[0],"Nmat=2")
            self.assertEqual({line.split()[-1] for line in lines[1:]},{"1","2"})
            self.assertEqual(sum(m["voxels"] for m in result["materials"]),result["voxels"])
            self.assertLess(max(m["volume_relative_error"] for m in result["materials"]),.03)
