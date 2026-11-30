import unittest
from math import fsum
from dustphysics.coupling import Parcel, MaterialSample, UniformGrid, bulk_optics, spatial_optics

class SpatialTests(unittest.TestCase):
    def setUp(self):
        self.grid = UniformGrid((0,0,0),(1,2,3),(3,2,2))
        self.spectrum = (MaterialSample(550e-9,1.5,0.01), MaterialSample(4e-3,1.5,0))
        self.parcels = [Parcel((0,0,0),(0,0,0),1e-6,3),
                        Parcel((0.5,1,1),(0,0,0),2e-6,5),
                        Parcel((1,2,3),(0,0,0),1e-6,7)]

    def test_integrated_optics_conserved(self):
        cells = spatial_optics(self.parcels,self.grid,self.spectrum)
        self.assertEqual(set(cells),{(0,0,0),(1,1,1)})
        v = self.grid.cell_volume_m3
        whole = bulk_optics(self.parcels,12*v,self.spectrum)
        for j,w in enumerate(whole):
            for key in ("extinction_m_inv","absorption_m_inv","scattering_m_inv"):
                actual = fsum(getattr(rows[j],key)*v for rows in cells.values())
                target = getattr(w,key)*12*v
                self.assertAlmostEqual(actual/max(abs(target),1e-30),target/max(abs(target),1e-30),places=12)

    def test_domain_boundary(self):
        self.assertEqual(self.grid.cell((1,2,3)),(1,1,1))
        for x in ((3,0,0),(-0.1,0,0),(0,4,0),(0,0,6)):
            with self.assertRaises(ValueError):
                self.grid.cell(x)

    def test_empty_grid(self):
        self.assertEqual(spatial_optics([],self.grid,self.spectrum),{})
        with self.assertRaises(ValueError):
            spatial_optics([],self.grid,[])
