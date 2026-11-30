import unittest
import mitsuba as mi
import numpy as np
from dustphysics.coupling import UniformGrid, BulkOptics
from dustphysics.transport import make_volume, mitsuba_volumes, medium, load_spatial_report

class TransportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mi.set_variant("scalar_rgb")

    def setUp(self):
        self.grid = UniformGrid((10,20,30),(2,3,4),(3,2,2))
        self.w = 550e-9
        self.cells = {(2,1,0):[BulkOptics(self.w,4,1,3)],
                      (0,0,1):[BulkOptics(self.w,2,2,0)]}

    def test_real_mitsuba_grid_queries(self):
        volumes = mitsuba_volumes(make_volume(self.grid,self.w,self.cells))
        for point,e,a in [((15,24.5,32),4,.75),((11,21.5,36+2),2,0),((11,21.5,32),0,0)]:
            it = mi.Interaction3f()
            it.p = mi.Point3f(*point)
            self.assertAlmostEqual(float(volumes["sigma_t"].eval_1(it)),e)
            self.assertAlmostEqual(float(volumes["albedo"].eval_1(it)),a)

    def test_construct_actual_medium(self):
        volume = make_volume(self.grid,self.w,self.cells)
        self.assertIsNotNone(medium(volume,{"type":"isotropic"}))
        with self.assertRaises(ValueError):
            medium(volume,{})

    def test_balance_and_missing_spectrum(self):
        with self.assertRaises(ValueError):
            make_volume(self.grid,self.w,{(0,0,0):[BulkOptics(self.w,3,1,1)]})
        with self.assertRaises(ValueError):
            make_volume(self.grid,1e-6,self.cells)

    def test_integrated_extinction_matches_cells(self):
        volume = make_volume(self.grid,self.w,self.cells)
        self.assertEqual(float(np.sum(volume.extinction))*self.grid.cell_volume_m3,6*self.grid.cell_volume_m3)
