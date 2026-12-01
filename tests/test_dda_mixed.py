import unittest
from benchmarks.dda_mixed import constituent_cases

class SpectralGeometryTests(unittest.TestCase):
    def test_wavelength_does_not_change_radii(self):
        materials=((1.5,.01),(1.7,.04))
        a=constituent_cases(1e-7,550e-9,materials)
        b=constituent_cases(1e-7,10e-6,materials)
        self.assertEqual([c.radius_m for c in a],[c.radius_m for c in b])
        self.assertEqual([(c.n,c.k) for c in a],[(c.n,c.k) for c in b])
        self.assertEqual({c.wavelength_m for c in b},{10e-6})
    def test_explicit_dispersion_samples(self):
        a=constituent_cases(1e-7,1e-6,((1.6,.03),(1.8,.05)))
        self.assertEqual([(c.n,c.k) for c in a],[(1.6,.03),(1.8,.05),(1.6,.03),(1.8,.05)])
        with self.assertRaises(ValueError):
            constituent_cases(1e-7,1e-6,((1.5,.01),))
