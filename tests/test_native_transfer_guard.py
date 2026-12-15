import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from dustphysics.transport import sparse_transfer_rows


class NativeTransferGuardTests(unittest.TestCase):
    def test_uint32_volume_product_guard_precedes_allocation(self):
        class OversizedKeys:
            def __len__(self):
                return (2**32-1)//6+1
        index=SimpleNamespace(keys=OversizedKeys(),shape=(2**20,)*3)
        with patch('numpy.zeros',side_effect=AssertionError('unexpected allocation')):
            with self.assertRaisesRegex(ValueError,'uint32 voxel indexing'):
                sparse_transfer_rows(index,[],max_bytes=2**64)

    def test_ordinary_transfer_retains_exact_key_and_value(self):
        key=(1<<59)+12345
        index=SimpleNamespace(keys=np.array([key],dtype=np.int64),
            levels=[0],offsets=[0,1],shape=(2**20,)*3)
        row=sparse_transfer_rows(index,[.25],max_bytes=24)[0,0,:,0]
        self.assertEqual(sum(int(row[i+1])<<(16*i) for i in range(4)),key)
        self.assertEqual(row[-1],.25)
