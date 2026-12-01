import unittest
from math import pi
import numpy as np
import miepython
from dustphysics.scattering import SphereCase,mie_cross_sections
from dustphysics.cluster_reference import (polydisperse_reference,cluster_reference,
    rotational_average)

class PolydisperseTests(unittest.TestCase):
    def setUp(self):
        self.a=SphereCase(8e-8,5.5e-7,1.5,.01)
        self.b=SphereCase(1.2e-7,5.5e-7,1.7,.04)
        self.centers=np.array([[0,0,0],[0,0,3e-7]])
        self.mu=np.linspace(-1,1,101)

    def test_independent_native_amplitude_reference(self):
        old=miepython.get_time_convention()
        inc,coh=polydisperse_reference([self.a,self.b],self.centers,self.mu,0.,max_pairs=1)
        fields=[]
        with miepython.time_convention("-"):
            for c in (self.a,self.b):
                cross,_=mie_cross_sections(c)
                fields.append(np.asarray(miepython.S1_S2(complex(c.n,-c.k),
                    2*pi*c.radius_m/c.wavelength_m,self.mu,norm="one"))*np.sqrt(cross[2]))
        expected_inc=.5*(np.sum(abs(fields[0])**2,axis=0)+np.sum(abs(fields[1])**2,axis=0))
        factor=np.exp(1j*2*pi/self.a.wavelength_m*3e-7*(1-self.mu))
        expected_coh=.5*np.sum(abs(fields[0]+fields[1]*factor)**2,axis=0)
        np.testing.assert_allclose(inc,expected_inc,rtol=1e-12)
        np.testing.assert_allclose(coh,expected_coh,rtol=1e-12)
        self.assertEqual(miepython.get_time_convention(),old)
        self.assertTrue(np.all(coh<=2*inc*(1+1e-14)))

    def test_rotational_average_against_direct_quadrature(self):
        # At fixed scattering angle, orientation makes q·d uniform on
        # [-|q|d,+|q|d]. Directly rotate the separation and integrate.
        mu=np.array([-.7,.25,1.])
        inc,coh=polydisperse_reference([self.a,self.b],self.centers,mu,None,
                          max_pairs=1,orientation_average=True)
        nodes,weights=np.polynomial.legendre.leggauss(40)
        for k,m in enumerate(mu):
            q=np.array([-np.sqrt(1-m*m),0,1-m])
            q=q/np.linalg.norm(q) if m!=1 else np.array([0.,0.,1.])
            perpendicular=np.array([0.,1.,0.])
            direct=[]
            for node in nodes:
                d=3e-7*(node*q+np.sqrt(1-node*node)*perpendicular)
                _,value=polydisperse_reference([self.a,self.b],[[0,0,0],d],
                                               [m],0.,max_pairs=1)
                direct.append(value[0])
            self.assertAlmostEqual(float(np.dot(weights,direct)/2/coh[k]),1,places=10)

    def test_identical_specialization_and_geometry(self):
        cases=[self.a,self.a]
        a=polydisperse_reference(cases,self.centers,self.mu,0.,max_pairs=1)
        b=cluster_reference(self.a,self.centers,self.mu,0.,max_pairs=1)
        np.testing.assert_array_equal(a,b)
        a=polydisperse_reference(cases,self.centers,self.mu,None,max_pairs=1,orientation_average=True)
        b=rotational_average(self.a,self.centers,self.mu,max_pairs=1)
        np.testing.assert_array_equal(a,b)
        with self.assertRaisesRegex(ValueError,"non-overlapping"):
            polydisperse_reference([self.a,self.b],[[0,0,0],[0,0,1.9e-7]],self.mu,0.,max_pairs=1)
        with self.assertRaisesRegex(ValueError,"common host wavelength"):
            polydisperse_reference([self.a,SphereCase(1e-7,1e-6,1.5,.01)],self.centers,self.mu,0.,max_pairs=1)
