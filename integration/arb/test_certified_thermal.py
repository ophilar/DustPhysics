import unittest
from math import nextafter,inf
from flint import arb,ctx
from dustphysics.certified_thermal import planck_enclosure
from dustphysics.thermal import planck_contrast,planck_wavelength
from dustphysics.certified_arithmetic import ball


class CertifiedThermalTests(unittest.TestCase):
    def test_radiance_and_near_equal_contrast(self):
        budget=dict(initial_bits=32,target_bits=80,max_bits=256)
        hot=nextafter(300.,inf)
        for wave in (5e-7,10e-6,1e-3):
            bits,radiance=planck_enclosure(wave,hot,**budget)
            self.assertGreaterEqual(radiance.rel_accuracy_bits(),80)
            self.assertAlmostEqual(float(radiance)/planck_wavelength(wave,hot),1.,places=11)
            bits,contrast=planck_enclosure(wave,hot,reference_k=300.,**budget)
            self.assertGreaterEqual(contrast.rel_accuracy_bits(),80)
            self.assertGreater(float(contrast),0.)
            self.assertAlmostEqual(float(contrast)/planck_contrast(wave,hot,300.),1.,places=11)
            # Independent subtraction at enough precision to resolve the gap.
            with ctx.workprec(256):
                w=ball(wave)
                h,c,k=arb("6.62607015e-34"),arb(299792458),arb("1.380649e-23")
                def direct(t):
                    return 2*h*c*c/(w**5*(h*c/(k*w*ball(t))).expm1())
                self.assertTrue(contrast.overlaps(direct(hot)-direct(300.)))
        self.assertTrue(planck_enclosure(1e-5,300.,reference_k=300.,**budget)[1].is_zero())
