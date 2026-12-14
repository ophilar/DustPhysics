import unittest
from itertools import product

import numpy as np

from dustphysics.coupling import BulkOptics, UniformGrid
from dustphysics.transport import make_packed_volume, make_volume, mitsuba_volumes


class PackedOpticsTests(unittest.TestCase):
    def setUp(self):
        self.grid = UniformGrid((1.,-2.,3.),(.5,.25,.125),(8,8,8))
        self.w = 550e-9

    def test_dense_reference_parity(self):
        cells = {(2,(0,0,0)): (BulkOptics(self.w,3.,2.,1.),),
                 (1,(2,0,0)): (BulkOptics(self.w,2.,0.,2.),),
                 (0,(7,7,7)): (BulkOptics(self.w,1.,1.,0.),)}
        packed = make_packed_volume(self.grid,self.w,cells,max_volume_bytes=1024)
        expanded = {}
        for (level,cell),rows in cells.items():
            scale = 2**level
            for key in product(*(range(i*scale,(i+1)*scale) for i in cell)):
                expanded[key] = rows
        dense = make_volume(self.grid,self.w,expanded)
        points = list(product(*(range(n) for n in self.grid.shape)))
        ids = packed.index.lookup(points)
        for name in ('extinction','albedo'):
            values = np.zeros(len(points),dtype=np.float32)
            values[ids>=0] = getattr(packed,name)[ids[ids>=0]]
            expected = [getattr(dense,name)[z,y,x,0] for x,y,z in points]
            np.testing.assert_array_equal(values,expected)
        self.assertEqual(packed.nbytes,92)
        self.assertLess(packed.nbytes,dense.extinction.nbytes+dense.albedo.nbytes)
        with self.assertRaisesRegex(TypeError,'qualified sparse native backend'):
            mitsuba_volumes(packed)

    def test_validation_and_exact_budget(self):
        key = (0,(0,0,0))
        cells = {key:(BulkOptics(self.w,1.,.5,.5),)}
        with self.assertRaisesRegex(ValueError,'budget'):
            make_packed_volume(self.grid,self.w,cells,max_volume_bytes=35)
        self.assertEqual(make_packed_volume(self.grid,self.w,cells,max_volume_bytes=36).nbytes,36)
        for rows in ((BulkOptics(self.w,2.,.5,.5),),
                     (BulkOptics(self.w,1e-80,1e-80,0.),),
                     (BulkOptics(self.w,1.,1e-12,1.-1e-12),),
                     (BulkOptics(2*self.w,1.,.5,.5),)):
            with self.assertRaises(ValueError):
                make_packed_volume(self.grid,self.w,{key:rows},max_volume_bytes=1024)
        empty = make_packed_volume(self.grid,self.w,{},max_volume_bytes=8)
        self.assertEqual(empty.nbytes,8)
        self.assertFalse(empty.extinction.flags.writeable)
