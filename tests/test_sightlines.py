import math
import unittest

from dustphysics.coupling import UniformGrid, BulkOptics
from dustphysics.transport import sightline_segments, direct_spectral_sightline


class SightlineTests(unittest.TestCase):
    def setUp(self):
        self.grid=UniformGrid((0.,0.,0.),(10.,1.,1.),(6,2,2))
        self.w=(520e-9,10e-6)
        def rows(a,b):
            return [BulkOptics(w,e,e,0.) for w,e in zip(self.w,(a,b))]
        self.cells={(0,0,0):rows(.1,.01),(2,0,0):rows(.2,.02),
                    (4,0,0):rows(.3,.03),(0,1,0):rows(.4,.04)}

    def test_30_50_metres_same_spatial_cloud(self):
        for x,depth,occupied in ((30.,3.,20.),(50.,6.,30.)):
            r=direct_spectral_sightline(self.grid,self.cells,self.w,(0.,.5,.5),(x,.5,.5))
            self.assertAlmostEqual(r["distance_m"],x)
            self.assertAlmostEqual(r["occupied_path_m"],occupied)
            for s,tau in zip(r["spectrum"],(depth,depth/10)):
                self.assertAlmostEqual(s["optical_depth"],tau)
                self.assertAlmostEqual(s["direct_transmittance"],math.exp(-tau))

    def test_parallel_cell_boundary_counts_once(self):
        r=direct_spectral_sightline(self.grid,self.cells,self.w,(0.,1.,.5),(50.,1.,.5))
        self.assertAlmostEqual(r["occupied_path_m"],10.)
        self.assertAlmostEqual(r["spectrum"][0]["optical_depth"],4.)

    def test_oblique_partial_and_reversed_segments(self):
        p,q=(5.,.5,.5),(15.,1.5,.5)
        for a,b in ((p,q),(q,p)):
            segments=sightline_segments(self.grid,self.cells,a,b)
            self.assertEqual(len(segments),1)
            self.assertAlmostEqual(segments[0][3],math.sqrt(101)/2)
        inside=direct_spectral_sightline(self.grid,self.cells,self.w,(1.,.5,.5),(2.,.5,.5))
        self.assertAlmostEqual(inside["spectrum"][0]["optical_depth"],.1)

    def test_empty_and_outside(self):
        r=direct_spectral_sightline(self.grid,{},self.w,(0.,.5,.5),(50.,.5,.5))
        self.assertEqual([s["direct_transmittance"] for s in r["spectrum"]],[1.,1.])
        with self.assertRaises(ValueError):
            direct_spectral_sightline(self.grid,self.cells,self.w,(0.,.5,.5),(70.,.5,.5))
