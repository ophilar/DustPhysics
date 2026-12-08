import unittest
from fractions import Fraction
from math import nextafter,inf
from flint import arb,ctx
from dustphysics.particles import Gas,Sphere,brownian_encounter_kernel,settling_encounter_kernel
from dustphysics.certified_particles import collision_enclosure

class CertifiedParticlesTests(unittest.TestCase):
    def setUp(self):
        self.gas=Gas(300,1.85e-5,1.2,66e-9)
        self.small=Sphere(2.5e-6,2690)
        self.large=Sphere(10e-6,2690)

    def evaluate(self,a,b,g=9.81,**kwargs):
        return collision_enclosure(a,b,self.gas,g,**({"target_bits":80,"initial_bits":32,"max_bits":256}|kwargs))

    def test_nominal_and_context_restoration(self):
        original=ctx.prec
        bits,kb,kg=self.evaluate(self.small,self.large)
        self.assertEqual(ctx.prec,original)
        self.assertGreater(bits,32)
        self.assertGreaterEqual(kb.rel_accuracy_bits(),80)
        self.assertGreaterEqual(kg.rel_accuracy_bits(),80)
        self.assertAlmostEqual(float(kb)/brownian_encounter_kernel(self.small,self.large,self.gas),1.,places=12)
        self.assertAlmostEqual(float(kg)/settling_encounter_kernel(self.small,self.large,self.gas,9.81),1.,places=12)

    def test_known_zero_settling(self):
        self.assertTrue(self.evaluate(self.small,self.small)[2].is_zero())
        self.assertTrue(self.evaluate(self.small,self.large,0.)[2].is_zero())
        a=Sphere(1e-6,self.gas.density)
        b=Sphere(2e-6,self.gas.density)
        self.assertTrue(self.evaluate(a,b)[2].is_zero())

    def test_nearly_equal_particles_require_refinement(self):
        near=Sphere(nextafter(self.small.diameter,inf),self.small.density)
        bits,kb,kg=self.evaluate(self.small,near)
        self.assertGreater(bits,80)
        self.assertGreaterEqual(kg.rel_accuracy_bits(),80)
        self.assertGreater(float(kg),0.)
        reverse=self.evaluate(near,self.small)[2]
        self.assertTrue(kg.overlaps(reverse))
        with self.assertRaisesRegex(ArithmeticError,"precision budget exhausted"):
            self.evaluate(self.small,near,initial_bits=32,max_bits=80)

    def test_exact_nominal_fraction_inputs(self):
        gas=Gas(300,Fraction("1.85e-5"),Fraction("1.2"),Fraction("66e-9"))
        a=Sphere(Fraction("2.5e-6"),2690)
        b=Sphere(Fraction("10e-6"),2690)
        bits,kb,kg=collision_enclosure(a,b,gas,Fraction("9.81"),target_bits=80,initial_bits=32,max_bits=256)
        with ctx.workprec(bits):
            ratio=kg/kb
            self.assertTrue(ratio>arb("936.9912619152"))
            self.assertTrue(ratio<arb("936.9912619153"))
