import unittest
from itertools import product
from math import fsum
from types import SimpleNamespace

from benchmarks.reconstruction_convergence import density_error, hierarchy_errors


class HierarchyConvergenceTests(unittest.TestCase):
    def test_mixed_leaves_and_missing_reference_mass(self):
        grid=SimpleNamespace(origin_m=(0.,)*3,spacing_m=(.5,)*3,shape=(8,)*3)
        counts={(2,2,2):{1e-6:3.},(3,3,3):{1e-6:2.},(6,6,6):{1e-6:5.}}
        leaves={(1,(1,1,1)):{1e-6:4.},(0,(4,4,4)):{1e-6:6.}}
        expanded={}
        for (level,cell),row in leaves.items():
            scale=2**level
            for key in product(*(range(i*scale,(i+1)*scale) for i in cell)):
                expanded[key]={d:n/scale**3 for d,n in row.items()}
        reference,truth=hierarchy_errors(leaves,counts,grid,10.)
        expected=fsum(abs(fsum(expanded.get(key,{}).values())-
                          fsum(counts.get(key,{}).values()))/10.
                      for key in expanded.keys()|counts.keys())
        self.assertAlmostEqual(reference,expected,places=14)
        self.assertAlmostEqual(truth,density_error(expanded,.5,10.),places=14)

    def test_exact_and_empty_hierarchy(self):
        grid=SimpleNamespace(origin_m=(0.,)*3,spacing_m=(.5,)*3,shape=(8,)*3)
        counts={(2,2,2):{1e-6:1.}}
        exact={(0,key):row for key,row in counts.items()}
        reference,truth=hierarchy_errors(exact,counts,grid,1.)
        self.assertEqual(reference,0.)
        self.assertAlmostEqual(truth,density_error(counts,.5,1.))
        self.assertEqual(hierarchy_errors({},counts,grid,1.),(1.,1.))
        with self.assertRaisesRegex(ValueError,"Overlapping"):
            hierarchy_errors({**exact,(1,(1,1,1)):{1e-6:1.}},counts,grid,1.)
