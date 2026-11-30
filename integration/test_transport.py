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

    def test_native_radiative_transfer_against_beer_lambert(self):
        # A two-layer purely absorbing slab. All orthographic rays travel
        # normally through both layers. Unit incident radiance; no emission.
        from math import exp
        grid = UniformGrid((0,0,0),(0.5,0.5,0.5),(2,2,2))
        cells = {(x,y,z):[BulkOptics(self.w,e,e,0)]
                 for x in range(2) for y in range(2)
                 for z,e in enumerate((0.2,1.4))}
        slab = medium(make_volume(grid,self.w,cells),{"type":"isotropic"})
        transform = mi.ScalarTransform4f
        scene = mi.load_dict({
            "type":"scene",
            "integrator":{"type":"volpath"},
            "sensor":{"type":"orthographic",
                      "to_world":transform.look_at(origin=[.5,.5,-1],target=[.5,.5,0],up=[0,1,0])
                                 @ transform.scale([.2,.2,1]),
                      "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                      "sampler":{"type":"independent","sample_count":65536}},
            "slab":{"type":"cube","to_world":transform.translate([.5,.5,.5]) @ transform.scale([.5,.5,.5]),
                    "bsdf":{"type":"null"},"interior":slab},
            "background":{"type":"constant","radiance":1.0}})
        actual = np.asarray(mi.render(scene,seed=42,spp=65536))
        expected = exp(-.5*(.2+1.4))
        print(f"Mitsuba absorbing slab: actual={actual.tolist()}, Beer-Lambert={expected}")
        self.assertTrue(np.all(np.abs(actual-expected)<0.015),actual)

    def test_native_mie_phase(self):
        from dustphysics.phase import mixture_phase
        from dustphysics.coupling import Parcel, MaterialSample
        table = mixture_phase([Parcel((0,0,0),(0,0,0),3e-7,1)],
                              MaterialSample(self.w,1.5,0.01),16,1024,1e-3)
        plugin = mi.load_dict(table.mitsuba_config())
        self.assertIsNotNone(plugin)
        self.assertIsNotNone(medium(make_volume(self.grid,self.w,self.cells),table.mitsuba_config()))
