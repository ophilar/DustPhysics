import unittest
import numpy as np
from benchmarks.record_plume import camera_projection,matching_inventory


class PlumeViewerTests(unittest.TestCase):
    def test_camera_projection_preserves_pose_and_horizontal_fov(self):
        view={"camera_m":[35,0,1.5],"target_m":[5,0,1.5]}
        settings={"camera_up":[0,0,1],"film_width":160,"film_height":120,
                  "horizontal_fov_deg":5}
        origin,R,focal,shape=camera_projection(view,settings)
        np.testing.assert_allclose(R.T@R,np.eye(3))
        self.assertAlmostEqual(np.linalg.det(R),1.)
        np.testing.assert_allclose(R[:,2],[-1,0,0])
        np.testing.assert_allclose(R[:,1],[0,0,-1])
        camera=R.T@(np.asarray(view["target_m"])-origin)
        np.testing.assert_allclose(camera,[0,0,30])
        self.assertEqual(shape,(160,120))
        self.assertAlmostEqual(np.degrees(2*np.arctan(80/focal)),5.)
        with self.assertRaises(ValueError):
            camera_projection(view,{**settings,"camera_up":[1,0,0]})

    def test_reject_mismatched_snapshot_or_audit(self):
        state={"time_s":.49,"snapshot_label_s":.5,"snapshot_sha256":"sha1"}
        report={"snapshot":{"inventory":state,"mass_audit_sha256":"audit"}}
        matching_inventory(report,state,"audit")
        for changed in ({**state,"time_s":.5},{**state,"snapshot_sha256":"sha2"}):
            with self.assertRaises(ValueError):
                matching_inventory(report,changed,"audit")
        with self.assertRaises(ValueError):
            matching_inventory(report,state,"other")

    def test_voxels_reuse_native_assignment_and_conserve_volume(self):
        from math import pi
        from dustphysics.coupling import UniformGrid,Parcel
        from benchmarks.record_plume import density_voxels
        grid=UniformGrid((1.,2.,3.),(.5,.5,.5),(2,1,1))
        parcels=[Parcel((1.1,2.1,3.1),(0.,0.,0.),1e-5,1e6),
                 Parcel((1.2,2.1,3.1),(0.,0.,0.),2e-5,2e6),
                 Parcel((1.7,2.1,3.1),(0.,0.,0.),1e-5,3e6)]
        centers,f=density_voxels(parcels,grid,max_points=3,max_voxels=2)
        np.testing.assert_allclose(centers,[[1.25,2.25,3.25],[1.75,2.25,3.25]])
        self.assertAlmostEqual(float(sum(f))*grid.cell_volume_m3/
            (pi/6*sum(p.multiplicity*p.diameter_m**3 for p in parcels)),1.,places=14)
        with self.assertRaisesRegex(ValueError,"voxel"):
            density_voxels(parcels,grid,max_points=3,max_voxels=1)
