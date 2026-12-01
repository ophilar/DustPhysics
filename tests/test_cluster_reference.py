import unittest
import numpy as np
from dustphysics.scattering import SphereCase
from dustphysics.cluster_reference import cluster_reference,rotational_average,integrated_cluster_reference

class ClusterReferenceTests(unittest.TestCase):
    def setUp(self):
        self.sphere=SphereCase(1e-7,5.5e-7,1.5,.01)
        self.centers=np.array([[0,0,0],[2.5e-7,0,0],[0,3e-7,0],[0,0,3.5e-7]])

    def test_forward_and_translation(self):
        mu=np.linspace(-1,1,21)
        a,b=cluster_reference(self.sphere,self.centers,mu,.3,max_pairs=6)
        c,d=cluster_reference(self.sphere,self.centers+[1e-6,2e-6,-3e-6],mu,.3,max_pairs=6)
        np.testing.assert_allclose(a,c)
        np.testing.assert_allclose(b,d,rtol=1e-12,atol=1e-28)
        self.assertAlmostEqual(b[-1]/a[-1],4)
        self.assertTrue(np.all(b>=0))

    def test_exact_rotation_average_against_direction_quadrature(self):
        # For a uniform cluster orientation, q's direction is uniform on S².
        # Independent direct complex-amplitude quadrature uses Gauss-Legendre
        # polar nodes and a periodic azimuth grid.
        mu=np.array([-.9,.1,.8,1.])
        a,b=rotational_average(self.sphere,self.centers,mu,max_pairs=6)
        z,w=np.polynomial.legendre.leggauss(48)
        phi=np.arange(96)*2*np.pi/96
        directions=np.stack(np.broadcast_arrays(
            np.sqrt(1-z[:,None]**2)*np.cos(phi),
            np.sqrt(1-z[:,None]**2)*np.sin(phi),
            z[:,None]+np.zeros_like(phi)),axis=-1)
        dots=directions@self.centers.T
        for i,cosine in enumerate(mu):
            q=2*np.pi/self.sphere.wavelength_m*np.sqrt(2*(1-cosine))
            direct=np.abs(np.exp(1j*q*dots).sum(axis=-1))**2
            average=np.sum(w*direct.mean(axis=1))/2
            self.assertAlmostEqual(b[i]/a[i],average/len(self.centers),places=11)

    def test_pair_budget_and_overlap(self):
        with self.assertRaisesRegex(ValueError,"pair budget"):
            rotational_average(self.sphere,self.centers,[0.],max_pairs=5)
        with self.assertRaisesRegex(ValueError,"non-overlapping"):
            rotational_average(self.sphere,[[0,0,0],[1e-7,0,0]],[0.],max_pairs=1)

    def test_integrated_single_sphere_exact_cross_section(self):
        from dustphysics.scattering import mie_cross_sections
        cross,_=mie_cross_sections(self.sphere)
        result=integrated_cluster_reference(self.sphere,[[0,0,0]],max_pairs=0,
                         initial_order=8,max_order=64,relative_tolerance=1e-8)
        self.assertAlmostEqual(result["incoherent_scattering_m2"]/cross[2],1,places=12)
        self.assertAlmostEqual(result["coherent_uncoupled_scattering_m2"]/cross[2],1,places=8)
        self.assertGreaterEqual(len(result["quadrature_history"]),2)

    def test_integrated_cluster_rotation_about_incidence(self):
        rotation=np.array([[0,-1,0],[1,0,0],[0,0,1]])
        options=dict(max_pairs=6,initial_order=12,max_order=96,relative_tolerance=1e-7)
        a=integrated_cluster_reference(self.sphere,self.centers,**options)
        b=integrated_cluster_reference(self.sphere,self.centers@rotation.T,**options)
        self.assertAlmostEqual(a["coherent_uncoupled_scattering_m2"]/
                               b["coherent_uncoupled_scattering_m2"],1,places=7)

    def test_exhausted_angular_budget_fails(self):
        with self.assertRaisesRegex(ArithmeticError,"failed tolerance"):
            integrated_cluster_reference(self.sphere,self.centers,max_pairs=6,
                 initial_order=2,max_order=4,relative_tolerance=1e-12)
