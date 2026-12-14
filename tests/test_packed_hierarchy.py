import unittest
from itertools import product
from types import SimpleNamespace

import numpy as np

from dustphysics.reconstruction import PackedDyadicIndex, direct_hierarchy


class PackedHierarchyTests(unittest.TestCase):
    def setUp(self):
        self.grid = SimpleNamespace(shape=(8,12,16), origin_m=(0.,)*3,
                                    spacing_m=(.25,)*3)

    def test_mixed_levels_match_independent_fine_expansion(self):
        leaves = {(2,(0,1,2)), (1,(2,0,0)), (0,(7,11,15)), (0,(0,0,0))}
        index = PackedDyadicIndex(self.grid, leaves, max_bytes=1024)
        order = list(index.ordered_leaves())
        self.assertEqual(set(order), leaves)
        self.assertEqual(order, list(PackedDyadicIndex(self.grid, reversed(sorted(leaves)),
                                                        max_bytes=1024).ordered_leaves()))
        expanded = {}
        for row, (level, cell) in enumerate(order):
            scale = 2**level
            for point in product(*(range(i*scale,(i+1)*scale) for i in cell)):
                self.assertNotIn(point, expanded)
                expanded[point] = row
        points = list(product(*(range(-1,n+1) for n in self.grid.shape)))
        np.testing.assert_array_equal(index.lookup(points), [expanded.get(p,-1) for p in points])
        self.assertEqual(index.nbytes, 8*4+8*4+4*3)
        self.assertFalse(index.keys.flags.writeable)

    def test_budget_validation_and_empty(self):
        with self.assertRaisesRegex(ValueError, 'budget'):
            PackedDyadicIndex(self.grid, {(1,(0,0,0))}, max_bytes=27)
        index = PackedDyadicIndex(self.grid, {(1,(0,0,0))}, max_bytes=28)
        self.assertEqual(index.nbytes,28)
        with self.assertRaisesRegex(ValueError, 'Overlapping'):
            PackedDyadicIndex(self.grid, {(1,(0,0,0)),(0,(1,1,1))}, max_bytes=1024)
        empty = PackedDyadicIndex(self.grid, {}, max_bytes=8)
        self.assertEqual(empty.nbytes,8)
        np.testing.assert_array_equal(empty.lookup([[0,0,0],[1,1,1]]),[-1,-1])
        with self.assertRaisesRegex(ValueError, 'integer'):
            index.lookup([[0.,0.,0.]])

    def test_large_sparse_grid_never_allocates_dense_array(self):
        grid = SimpleNamespace(shape=(2**20,)*3)
        leaves = {(19,(1,1,1)),(0,(0,0,0))}
        index = PackedDyadicIndex(grid, leaves, max_bytes=64)
        self.assertEqual(index.nbytes,48)
        np.testing.assert_array_equal(index.lookup([[2**20-1]*3,[0,0,0],[1,0,0],
                                                    [2**20]*3]), [1,0,-1,-1])
        np.testing.assert_array_equal(index.lookup(np.array([[2**64-1,0,0]],dtype=np.uint64)),[-1])

    def test_direct_reconstruction_payload_order(self):
        p = SimpleNamespace(position_m=(1.,1.25,1.5), diameter_m=1e-6, multiplicity=3.)
        leaves, _, _ = direct_hierarchy([p], self.grid, bandwidth=lambda p:(.4,)*3,
            admit_support=lambda p,h:True, admit_cell=lambda level,cell:True,
            max_level=2, relative_volume_l1=.2,max_parcels=1,max_contributions=10000)
        index = PackedDyadicIndex(self.grid, leaves,max_bytes=100000)
        payload = np.asarray([leaves[key][p.diameter_m] for key in index.ordered_leaves()])
        self.assertAlmostEqual(float(payload.sum()),p.multiplicity)
        for row,(level,cell) in enumerate(index.ordered_leaves()):
            self.assertEqual(index.lookup([tuple(i*2**level for i in cell)])[0],row)

    def test_unsigned_index_boundary_above_float_integer_precision(self):
        n = 2**60+1
        grid = SimpleNamespace(shape=(n,1,1))
        index = PackedDyadicIndex(grid, {(0,(n-1,0,0))}, max_bytes=28)
        points = np.array([[n-1,0,0],[n,0,0],[2**64-1,0,0]], dtype=np.uint64)
        np.testing.assert_array_equal(index.lookup(points), [0,-1,-1])
