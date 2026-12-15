import unittest
from fractions import Fraction
from math import nextafter, ulp
from random import Random

from dustphysics.reconstruction import tent_integral


class TentEndpointTests(unittest.TestCase):
    def test_nonzero_integral_at_both_support_endpoints(self):
        for left,right in ((-1.,nextafter(-1.,0.)),(nextafter(1.,0.),1.)):
            expected=(Fraction(right)-Fraction(left))**2/2
            self.assertEqual(tent_integral(left,right),float(expected))
            self.assertGreater(tent_integral(left,right),0.)

    def test_integral_against_exact_rational_reference(self):
        def cdf(x):
            x=min(Fraction(1),max(Fraction(-1),Fraction(x)))
            return (1+x)**2/2 if x<=0 else 1-(1-x)**2/2
        rng=Random(113)
        bounds=[(-1.,nextafter(-1.,0.)),(nextafter(1.,0.),1.)]
        bounds.extend(sorted((rng.uniform(-2.,2.),rng.uniform(-2.,2.))) for _ in range(1000))
        for left,right in bounds:
            expected=float(cdf(right)-cdf(left))
            self.assertLessEqual(abs(tent_integral(left,right)-expected),4*ulp(expected))
