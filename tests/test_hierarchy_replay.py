import unittest
from dataclasses import dataclass
from math import fsum,pi
from types import SimpleNamespace
from benchmarks.hierarchy_replay import prepare_field,population_fields


@dataclass
class Grid:
    origin_m:tuple=(0.,)*3
    spacing_m:tuple=(.25,)*3
    shape:tuple=(16,)*3
    cell_volume_m3:float=.25**3


class Geometry:
    queries=0
    def admit_support(self,p,h):
        self.queries+=1
        return True
    def admit_cell(self,level,cell):
        self.queries+=1
        return True


class HierarchyReplayTests(unittest.TestCase):
    def test_field_reuses_exact_thermal_population_for_optics_and_display(self):
        parcels=[SimpleNamespace(position_m=(2.,)*3,diameter_m=1e-6,multiplicity=n,temperature_k=t)
                 for n,t in ((3.,280.),(5.,330.))]
        spec=dict(bandwidth={'fixed_half_width_m':[.375]*3},method='auto',max_level=2,
                  relative_volume_l1=.5,max_parcels=2,max_contributions=10000,
                  max_leaves=1000,max_population_entries=2000)
        leaves,counts,volumes,receipt=prepare_field(parcels,Grid(),geometry=Geometry(),spec=spec,thermal=True)
        self.assertEqual(set(leaves),set(counts))
        self.assertEqual(set(leaves),set(volumes))
        self.assertAlmostEqual(fsum(row[1e-6] for row in counts.values()),8.)
        self.assertAlmostEqual(fsum(volumes.values())/(pi/6*1e-18),8.)
        self.assertTrue(receipt['thermal'])
        self.assertEqual(len(receipt['trials']),2)
        self.assertAlmostEqual(fsum(row.get((1e-6,330.),0.) for row in leaves.values()),5.)

    def test_invalid_solid_fraction_and_temperature_rejected(self):
        with self.assertRaisesRegex(ValueError,'solid fraction'):
            population_fields(Grid(),{(0,(1,1,1)):{1.:1.}},False)
        with self.assertRaisesRegex(ValueError,'temperature'):
            population_fields(Grid(),{(0,(1,1,1)):{(1e-6,0.):1.}},True)
