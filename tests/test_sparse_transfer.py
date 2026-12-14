import unittest
from types import SimpleNamespace

import numpy as np

from dustphysics.reconstruction import PackedDyadicIndex
from dustphysics.transport import sparse_transfer_rows


class SparseTransferTests(unittest.TestCase):
    def test_exact_64_bit_keys_and_level_order(self):
        grid = SimpleNamespace(shape=(2**20,)*3)
        leaves = {(0,(2**20-1,)*3),(19,(0,0,0)),(0,(0,0,2**20-1))}
        index = PackedDyadicIndex(grid,leaves,max_bytes=128)
        values = np.array([.5,1.,3.],dtype=np.float32)
        rows = sparse_transfer_rows(index,values,max_bytes=72)[0,:,:,0]
        for row,key,(level,_) in zip(rows,index.keys,index.ordered_leaves()):
            self.assertEqual(int(row[0]),level)
            recovered = sum(int(row[i+1]) << (16*i) for i in range(4))
            self.assertEqual(recovered,int(key))
        np.testing.assert_array_equal(rows[:,5],values)
        self.assertEqual(rows.nbytes,72)
        with self.assertRaisesRegex(ValueError,'budget'):
            sparse_transfer_rows(index,values,max_bytes=71)

    def test_empty_and_invalid_values(self):
        grid = SimpleNamespace(shape=(4,4,4))
        empty = PackedDyadicIndex(grid,{},max_bytes=8)
        self.assertEqual(sparse_transfer_rows(empty,[],max_bytes=24).shape,(1,1,6,1))
        index = PackedDyadicIndex(grid,{(0,(0,0,0))},max_bytes=32)
        for values in ([1e-80],[-1.],[float('inf')],[1.,2.]):
            with self.assertRaises(ValueError):
                sparse_transfer_rows(index,values,max_bytes=24)
        large = PackedDyadicIndex(SimpleNamespace(shape=(2**24+1,1,1)),{},max_bytes=8)
        with self.assertRaisesRegex(ValueError,'precision'):
            sparse_transfer_rows(large,[],max_bytes=24)
