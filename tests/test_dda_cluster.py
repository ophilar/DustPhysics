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
