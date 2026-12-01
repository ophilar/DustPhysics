import unittest
from unittest.mock import patch
from math import pi
from dustphysics.cloud_scale import (number_densities_from_mass_fractions,
                                    cloud_moments,homogeneous_optics)
from dustphysics.coupling import Parcel,MaterialSample,bulk_optics,bulk_optics_from_counts
from dustphysics.scattering import mie_sphere

class CloudScaleTests(unittest.TestCase):
    def test_mass_concentration_and_macroscopic_count(self):
        counts=number_densities_from_mass_fractions(1e-3,2650.,{1e-6:1.})
        small=cloud_moments(counts,2650.,1.)
        big=cloud_moments(counts,2650.,1e6)
        self.assertAlmostEqual(small.number_density_m3/(6e-3/(pi*2650.*1e-18)),1.)
        self.assertAlmostEqual(big.physical_particle_count/small.physical_particle_count,1e6)
        self.assertAlmostEqual(big.total_mass_kg,1000.)
        self.assertAlmostEqual(big.solid_volume_fraction,1e-3/2650.)
        self.assertEqual(big.characteristic_spacing_m,small.characteristic_spacing_m)

    def test_shared_closure_and_no_expansion(self):
        counts=number_densities_from_mass_fractions(1e-3,2650.,{1e-6:.2,5e-6:.8})
        spectrum=[MaterialSample(550e-9,1.5,.01)]
        with patch("dustphysics.coupling.mie_sphere",wraps=mie_sphere) as solve:
            optical=homogeneous_optics(counts,spectrum,100.)[0]
            self.assertEqual(solve.call_count,2)
        volume=1e6
        parcels=[Parcel((0.,0.,0.),(0.,0.,0.),d,n*volume) for d,n in counts.items()]
        old=bulk_optics(parcels,volume,spectrum)[0]
        new=bulk_optics_from_counts(counts,1.,spectrum)[0]
        self.assertAlmostEqual(old.extinction_m_inv/new.extinction_m_inv,1.)
        self.assertAlmostEqual(optical["optical_depth"],100*new.extinction_m_inv)
        self.assertAlmostEqual(cloud_moments(counts,2650.,volume).mass_concentration_kg_m3,1e-3)

    def test_empty_and_invalid_clouds(self):
        counts=number_densities_from_mass_fractions(0.,2650.,{1e-6:1.})
        self.assertIsNone(cloud_moments(counts,2650.,1.).characteristic_spacing_m)
        self.assertEqual(homogeneous_optics(counts,[MaterialSample(550e-9,1.5,.01)],10.)[0]["direct_transmittance"],1.)
        with self.assertRaises(ValueError):
            number_densities_from_mass_fractions(1e-3,2650.,{1e-6:.9})
        with self.assertRaises(ValueError):
            cloud_moments({1e-6:1e30},2650.,1.)
