import unittest
from math import isclose
from dustphysics.particles import (Gas, Sphere, diffusivity, relaxation_time, settling_velocity,
    brownian_encounter_kernel, settling_encounter_kernel)

class ParticleTests(unittest.TestCase):
    def setUp(self):
        self.gas = Gas(300, 1.85e-5, 1.2, 66e-9)
        self.small = Sphere(2.5e-6, 2690)
        self.large = Sphere(10e-6, 2690)

    def test_ledger_nominal_diffusivity_and_relaxation(self):
        self.assertTrue(isclose(diffusivity(self.small,self.gas), 1.0132799019487808e-11, rel_tol=1e-12))
        self.assertTrue(isclose(relaxation_time(self.small,self.gas), 5.383885555651073e-5, rel_tol=1e-12))

    def test_nominal_collision_reference(self):
        kb = brownian_encounter_kernel(self.small,self.large,self.gas)
        kg = settling_encounter_kernel(self.small,self.large,self.gas,9.81)
        self.assertTrue(isclose(kb, 9.85498076764010e-16, rel_tol=1e-12))
        self.assertTrue(isclose(kg, 9.23403086562154e-13, rel_tol=1e-12))
        self.assertTrue(isclose(kg/kb, 936.99126191524215, rel_tol=1e-12))

    def test_equal_particles(self):
        self.assertEqual(settling_encounter_kernel(self.small,self.small,self.gas,9.81), 0)
        self.assertGreater(brownian_encounter_kernel(self.small,self.small,self.gas),0)

    def test_neutral_buoyancy(self):
        self.assertEqual(settling_velocity(Sphere(1e-6,self.gas.density),self.gas,9.81),0)


    def test_adjacent_densities_near_neutral_buoyancy(self):
        from math import nextafter,inf
        from fractions import Fraction
        from dustphysics.particles import slip_factor
        for density in (nextafter(self.gas.density,inf),nextafter(self.gas.density,-inf)):
            particle=Sphere(1e-6,density)
            expected=float((Fraction(density)-Fraction(self.gas.density))*Fraction(9.81)
                           *Fraction(particle.diameter)**2*Fraction(slip_factor(particle,self.gas))
                           /(18*Fraction(self.gas.viscosity)))
            self.assertTrue(isclose(settling_velocity(particle,self.gas,9.81),expected,rel_tol=1e-14))

class ConvectiveReferenceTests(unittest.TestCase):
    def test_exact_relaxation_and_energy_conservation(self):
        from math import exp, pi
        from dustphysics.particles import Sphere,Gas,convection_relaxation_reference
        particle=Sphere(20e-6,2650.)
        gas=Gas(300.,1.8e-5,1.2,65e-9)
        kwargs=dict(heat_capacity=800.,particle_conductivity=2.,h_conv=2600.)
        tau=particle.mass*800./(pi*particle.diameter**2*2600.)
        for initial in (260.,300.,340.):
            for dt in (0.,tau*1e-8,tau,100*tau):
                result=convection_relaxation_reference(particle,gas,particle_k=initial,
                                                       duration_s=dt,**kwargs)
                self.assertAlmostEqual(result["temperature_k"],
                                       300.+(initial-300.)*exp(-dt/tau),places=11)
                self.assertEqual(result["particle_heat_j"]+result["gas_heat_j"],0.)
                self.assertAlmostEqual(result["relaxation_time_s"]/tau,1.,places=14)
                self.assertAlmostEqual(result["biot"],2600.*particle.diameter/12)
        with self.assertRaisesRegex(ValueError,"Biot"):
            convection_relaxation_reference(particle,gas,particle_k=340.,
                duration_s=tau,**{**kwargs,"particle_conductivity":.001})
