import unittest
from itertools import product
from math import fsum

import numpy as np

from dustphysics.coupling import UniformGrid
from dustphysics.volume_preview import density_preview, display_level


class VolumePreviewTests(unittest.TestCase):
    def test_mixed_resolution_against_independent_expansion(self):
        grid=UniformGrid((1.,-2.,3.),(.5,.25,.125),(8,8,8))
        leaves={(2,(0,0,0)):64*grid.cell_volume_m3*.125,
                (1,(2,0,0)):8*grid.cell_volume_m3*.25,
                (0,(7,7,7)):grid.cell_volume_m3*.5}
        fine=np.zeros((8,8,8),dtype=np.float64)
        for (depth,cell),volume in leaves.items():
            scale=2**depth
            for x,y,z in product(*(range(i*scale,(i+1)*scale) for i in cell)):
                fine[z,y,x]=volume/(scale**3*grid.cell_volume_m3)
        for level in range(4):
            scale=2**level
            size=8//scale
            expected=fine.reshape(size,scale,size,scale,size,scale).mean(axis=(1,3,5))
            actual,meta=density_preview(grid,leaves,level=level,reference_fraction=.5,
                                        max_bytes=5120,max_updates=512)
            np.testing.assert_array_equal(actual,(expected/.5).astype(np.float16))
            self.assertAlmostEqual(meta['deposited_solid_volume_m3'],fsum(leaves.values()))
            self.assertEqual(meta['relative_deposition_error'],0.)
            self.assertEqual(meta['origin_m'],grid.origin_m)
            self.assertEqual(meta['voxel_size_m'],tuple(h*scale for h in grid.spacing_m))
            self.assertFalse(actual.flags.writeable)

    def test_display_losses_are_separate_from_deposition(self):
        grid=UniformGrid((0.,)*3,(1.,)*3,(2,)*3)
        leaves={(0,(0,0,0)):.75,(0,(1,0,0)):1e-12}
        actual,meta=density_preview(grid,leaves,level=0,reference_fraction=.5,
                                    max_bytes=80,max_updates=2)
        self.assertEqual(meta['saturated_cells'],1)
        self.assertEqual(meta['underflow_cells'],1)
        self.assertEqual(meta['relative_deposition_error'],0.)
        self.assertAlmostEqual(meta['clipped_solid_volume_m3'],.5+1e-12)
        self.assertEqual(meta['encoded_solid_volume_m3'],.5)
        self.assertEqual(actual[0,0,0],1.)
        self.assertEqual(actual[0,0,1],0.)

    def test_huge_fine_grid_only_allocates_display_field(self):
        grid=UniformGrid((0.,)*3,(1.,)*3,(2**20,)*3)
        leaves={(19,(1,1,1)):float(8**19)*.25}
        actual,meta=density_preview(grid,leaves,level=18,reference_fraction=.5,
                                    max_bytes=640,max_updates=8)
        self.assertEqual(actual.shape,(4,4,4))
        self.assertEqual(meta['updates'],8)
        self.assertEqual(np.count_nonzero(actual),8)
        self.assertEqual(meta['relative_deposition_error'],0.)
        for opts,pattern in ((dict(max_bytes=639),'byte budget'),
                             (dict(max_updates=7),'update budget')):
            with self.assertRaisesRegex(ValueError,pattern):
                density_preview(grid,leaves,**(dict(level=18,reference_fraction=.5,
                                max_bytes=640,max_updates=8)|opts))

    def test_empty_and_invalid_geometry(self):
        grid=UniformGrid((0.,)*3,(1.,)*3,(4,)*3)
        opts=dict(level=1,reference_fraction=.5,max_bytes=80,max_updates=8)
        actual,meta=density_preview(grid,{},**opts)
        self.assertEqual(np.count_nonzero(actual),0)
        self.assertEqual(meta['input_solid_volume_m3'],0.)
        with self.assertRaisesRegex(ValueError,'Overlapping'):
            density_preview(grid,{(1,(0,0,0)):1.,(0,(0,0,0)):.5},**opts)
        with self.assertRaisesRegex(ValueError,'Invalid solid volume'):
            density_preview(grid,{(0,(0,0,0)):1.},**opts)

    def test_display_level_uses_finest_aligned_grid(self):
        grid=UniformGrid((0.,)*3,(1.,)*3,(160,20,16))
        self.assertEqual(display_level(grid,max_voxels=51200),0)
        self.assertEqual(display_level(grid,max_voxels=51199),1)
        self.assertEqual(display_level(grid,max_voxels=800),2)
        with self.assertRaisesRegex(ValueError,'aligned display level'):
            display_level(grid,max_voxels=799)
        with self.assertRaisesRegex(ValueError,'positive display voxel budget'):
            display_level(grid,max_voxels=0)
