import unittest
from math import pi
import numpy as np
from dustphysics.coupling import Parcel, MaterialSample
from dustphysics.phase import mixture_phase

class PhaseTests(unittest.TestCase):
    def test_normalization_and_asymmetry(self):
        p = [Parcel((0,0,0),(0,0,0),1e-7,3),Parcel((0,0,0),(0,0,0),3e-7,5)]
        table = mixture_phase(p,MaterialSample(550e-9,1.5,0.01),16,1024,1e-3)
        self.assertLessEqual(max(table.normalization_error,table.asymmetry_error,table.refinement_l1),1e-3)
        self.assertAlmostEqual(2*pi*np.trapezoid(table.values,np.linspace(-1,1,len(table.values))),1)
        self.assertGreater(table.reference_asymmetry,0)

    def test_reject_no_scattering(self):
        with self.assertRaisesRegex(ValueError,"positive total scattering"):
            mixture_phase([],MaterialSample(550e-9,1.5,0),16,32,1e-3)

    def test_refinement_budget_is_enforced(self):
        p = [Parcel((0,0,0),(0,0,0),3e-7,5)]
        with self.assertRaisesRegex(ValueError,"refinement exhausted"):
            mixture_phase(p,MaterialSample(550e-9,1.5,0),2,4,1e-12)


class PhasePopulationParityTests(unittest.TestCase):
    def test_explicit_population_and_parcels_have_identical_phase_weights(self):
        from dustphysics.phase import scattering_components,scattering_components_from_counts
        from dustphysics.coupling import MaterialSample,Parcel
        sample=MaterialSample(550e-9,1.5,.01)
        counts={1e-6:3,2e-6:5}
        parcels=[Parcel((0.,0.,0.),(0.,0.,0.),d,n) for d,n in counts.items()]
        self.assertEqual(scattering_components(parcels,sample),
                         scattering_components_from_counts(counts,sample))
