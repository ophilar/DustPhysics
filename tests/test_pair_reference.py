import unittest
import numpy as np
from dustphysics.scattering import SphereCase,mie_cross_sections
from dustphysics.pair_reference import pair_reference

class PairReferenceTests(unittest.TestCase):
    def test_forward_interference_and_incoherent_integral(self):
        sphere=SphereCase(1e-7,5.5e-7,1.5,.01)
        mu=np.linspace(-1,1,2049)
        incoherent,coherent=pair_reference(sphere,2.75e-7,mu)
        cross,_=mie_cross_sections(sphere)
        self.assertAlmostEqual(2*np.pi*np.trapezoid(incoherent,mu)/(2*cross[2]),1,places=5)
        self.assertAlmostEqual(coherent[-1]/incoherent[-1],2)
        self.assertTrue(np.all(coherent>=0))
        self.assertTrue(np.all(coherent<=2*incoherent*(1+1e-14)))
        # Separation is half a wavelength: destructive interference at 90 deg.
        self.assertLess(coherent[1024]/incoherent[1024],1e-28)

    def test_overlap_rejected(self):
        sphere=SphereCase(1e-7,5.5e-7,1.5,.01)
        with self.assertRaises(ValueError):
            pair_reference(sphere,1e-7,[0.])
