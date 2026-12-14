import unittest
from itertools import product
from fractions import Fraction
from types import SimpleNamespace

import numpy as np

from dustphysics.coupling import BulkOptics, UniformGrid
from dustphysics.transport import make_packed_volume, packed_majorant_grid


class PackedMajorantTests(unittest.TestCase):
    def test_independent_closed_box_reference(self):
        grid = UniformGrid((1.,-2.,3.),(.5,.25,.125),(8,12,16))
        w = 550e-9
        leaves = {(2,(0,1,2)):3.,(1,(2,0,0)):5.,(0,(7,11,15)):7.,(0,(0,0,0)):2.}
        volume = make_packed_volume(grid,w,{key:(BulkOptics(w,e,e,0.),)
                                            for key,e in leaves.items()})
        fine = {}
        for (level,cell),value in leaves.items():
            scale = 2**level
            for key in product(*(range(i*scale,(i+1)*scale) for i in cell)):
                fine[key] = value
        for res in ((1,1,1),(2,3,4),(3,5,7),(8,12,16)):
            actual, work = packed_majorant_grid(volume,res,max_bytes=100000,max_overlaps=100000)
            for cell in product(*(range(n) for n in res)):
                expected = max((value for key,value in fine.items()
                    if all(Fraction(i,n)<=Fraction(j+1,r) and Fraction(i+1,n)>=Fraction(j,r)
                           for i,n,j,r in zip(key,grid.shape,cell,res))),default=0.)
                self.assertEqual(actual[cell[2],cell[1],cell[0],0],expected)
            self.assertFalse(actual.flags.writeable)
            self.assertGreater(work,0)

    def test_budgets_and_vacuum(self):
        grid = UniformGrid((0.,)*3,(.5,)*3,(4,)*3)
        w = 550e-9
        volume = make_packed_volume(grid,w,{(2,(0,0,0)):(BulkOptics(w,2.,2.,0.),)})
        with self.assertRaisesRegex(ValueError,'byte budget'):
            packed_majorant_grid(volume,(2,2,2),max_bytes=31,max_overlaps=8)
        with self.assertRaisesRegex(ValueError,'overlap budget'):
            packed_majorant_grid(volume,(2,2,2),max_bytes=32,max_overlaps=7)
        actual,work = packed_majorant_grid(volume,(2,2,2),max_bytes=32,max_overlaps=8)
        self.assertEqual(work,8)
        np.testing.assert_array_equal(actual,2.)
        empty = make_packed_volume(grid,w,{})
        actual,work = packed_majorant_grid(empty,(2,2,2),max_bytes=32,max_overlaps=1)
        self.assertEqual(work,0)
        np.testing.assert_array_equal(actual,0.)

    def test_large_fine_grid_only_allocates_coarse_field(self):
        grid = UniformGrid((0.,)*3,(1.,)*3,(2**20,)*3)
        w = 550e-9
        volume = make_packed_volume(grid,w,{(19,(1,1,1)):(BulkOptics(w,3.,3.,0.),)})
        actual,work = packed_majorant_grid(volume,(4,4,4),max_bytes=256,max_overlaps=27)
        self.assertEqual(actual.nbytes,256)
        self.assertEqual(work,27)
        self.assertEqual(np.count_nonzero(actual),27)
        self.assertEqual(actual[0,0,0,0],0.)
