import unittest
from itertools import product
from random import Random
from types import SimpleNamespace
from unittest.mock import patch

from dustphysics import reconstruction as r


class HierarchyKernelReuseTests(unittest.TestCase):
    def test_children_reuse_axis_intervals_exactly(self):
        rng = Random(113)
        for _ in range(100):
            axes = tuple((rng.uniform(0,16),rng.uniform(.1,5)) for _ in range(3))
            level = rng.randrange(1,5)
            cell = tuple(rng.randrange(16//2**level) for _ in range(3))
            children = [tuple(2*i+j for i,j in zip(cell,offset))
                        for offset in product((0,1),repeat=3)]
            expected = [r.tent_box_stats(axes,level-1,child) for child in children]
            with patch.object(r,'tent_axis_stats',wraps=r.tent_axis_stats) as stats:
                actual = r.tent_children_stats(axes,level,cell)
                self.assertEqual(stats.call_count,6)
            self.assertEqual(actual,expected)

    def test_direct_traversal_matches_independent_child_evaluations(self):
        rng = Random(114)
        grid = SimpleNamespace(origin_m=(0.,)*3,spacing_m=(.25,)*3,shape=(16,)*3)
        parcels = [SimpleNamespace(position_m=tuple(rng.uniform(1,3) for _ in range(3)),
                    diameter_m=(1+i%3)*1e-6,multiplicity=10**rng.uniform(-4,4),
                    temperature_k=270.+i%4*20.) for i in range(32)]
        def reference(axes,level,cell):
            return [r.tent_box_stats(axes,level-1,tuple(2*i+j for i,j in zip(cell,offset)))
                    for offset in product((0,1),repeat=3)]
        for thermal in (False,True):
            for tolerance in (0.,.25,1.5):
                options=dict(bandwidth=lambda p:(.25,.375,.5),
                    admit_support=lambda p,h:True,admit_cell=lambda level,cell:level<2,
                    max_level=3,relative_volume_l1=tolerance,max_parcels=len(parcels),
                    max_contributions=1000000,preserve_temperature=thermal)
                with patch.object(r,'tent_children_stats',side_effect=reference):
                    expected=r.direct_hierarchy(parcels,grid,**options)
                actual=r.direct_hierarchy(parcels,grid,**options)
                self.assertEqual(actual,expected)
