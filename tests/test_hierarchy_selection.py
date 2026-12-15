import unittest
from math import fsum
from types import SimpleNamespace
from unittest.mock import patch
from dustphysics.reconstruction import reconstruct_counts, adaptive_cells, direct_hierarchy, select_hierarchy


class HierarchySelectionTests(unittest.TestCase):
    def setUp(self):
        self.grid=SimpleNamespace(origin_m=(0.,)*3,spacing_m=(.25,)*3,shape=(16,)*3)
        self.parcels=[SimpleNamespace(position_m=(1.8,2.,2.),diameter_m=1e-6,multiplicity=3.,temperature_k=280.),
                      SimpleNamespace(position_m=(2.2,2.,2.),diameter_m=1e-6,multiplicity=5.,temperature_k=330.)]
        self.common=dict(bandwidth=lambda p:(.375,)*3,admit_support=lambda p,h:True,
            max_parcels=2,max_contributions=10000,preserve_temperature=True)
        self.hierarchy=dict(max_level=2,relative_volume_l1=.5,admit_cell=lambda level,cell:True)

    def test_thermal_population_conservation_both_paths(self):
        counts,_=reconstruct_counts(self.parcels,self.grid,**self.common)
        posthoc,_=adaptive_cells(counts,self.grid,**self.hierarchy,preserve_temperature=True)
        direct,_,_=direct_hierarchy(self.parcels,self.grid,**self.common,**self.hierarchy)
        for leaves in (posthoc,direct):
            for p in self.parcels:
                self.assertAlmostEqual(fsum(row.get((p.diameter_m,p.temperature_k),0.) for row in leaves.values()),p.multiplicity)

    def test_auto_selects_fastest_measured_feasible_candidate(self):
        opts=dict(**self.common,**self.hierarchy,method='auto',max_leaves=1000,max_population_entries=2000)
        with patch('time.perf_counter',side_effect=[0.,2.,10.,11.]):
            leaves,receipt=select_hierarchy(self.parcels,self.grid,**opts)
        self.assertEqual(receipt['selected_method'],'direct')
        self.assertEqual(len(receipt['trials']),2)
        self.assertEqual(leaves,direct_hierarchy(self.parcels,self.grid,**self.common,**self.hierarchy)[0])
        with self.assertRaisesRegex(ValueError,'No hierarchy'):
            select_hierarchy(self.parcels,self.grid,**(opts|dict(max_leaves=1)))
        with self.assertRaisesRegex(ValueError,'Kernel support'):
            select_hierarchy(self.parcels,self.grid,**(opts|dict(admit_support=lambda p,h:False)))

    def test_auto_retains_feasible_candidate_after_other_work_budget_exhausted(self):
        from dustphysics.reconstruction import ReconstructionBudgetExceeded
        opts=dict(**self.common,**self.hierarchy,method='auto',max_leaves=1000,max_population_entries=2000)
        with patch('dustphysics.reconstruction.reconstruct_counts',side_effect=ReconstructionBudgetExceeded('fine budget')):
            leaves,receipt=select_hierarchy(self.parcels,self.grid,**opts)
        self.assertFalse(receipt['trials'][0]['feasible'])
        self.assertEqual(receipt['selected_method'],'direct')
        self.assertTrue(leaves)
