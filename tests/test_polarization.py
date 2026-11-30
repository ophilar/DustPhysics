import unittest
from math import pi
import numpy as np
import miepython
from dustphysics.coupling import Parcel, MaterialSample, bulk_optics
from dustphysics.polarization import mueller_mixture
from dustphysics.phase import scattering_components

class MuellerTests(unittest.TestCase):
    def setUp(self):
        self.sample = MaterialSample(550e-9,1.5,0.01)
        self.parcels = [Parcel((0,0,0),(0,0,0),1e-7,100),
                        Parcel((0,0,0),(0,0,0),3e-7,5)]
        self.mu = np.linspace(-1,1,2049)

    def test_scalar_normalization_and_bulk_balance(self):
        model = mueller_mixture(self.parcels,self.sample,self.mu,time_convention="+")
        values = model.phase_matrix_sr_inv
        weighted = scattering_components(self.parcels,self.sample)
        expected = sum(w*miepython.i_unpolarized(complex(c.n,-c.k),
                    2*pi*c.radius_m/c.wavelength_m,self.mu,norm="one")
                    for c,w,g in weighted)/model.total_scattering_cross_section_m2
        np.testing.assert_allclose(values[0,0],expected,rtol=1e-12)
        self.assertAlmostEqual(2*pi*np.trapezoid(values[0,0],self.mu),1,places=5)
        self.assertAlmostEqual(2*pi*np.trapezoid(self.mu*values[0,0],self.mu),model.asymmetry,places=5)
        row, = bulk_optics(self.parcels,0.02,[self.sample])
        integral = 2*pi*np.trapezoid(model.differential_coefficient(.02)[0,0],self.mu)
        self.assertAlmostEqual(integral/row.scattering_m_inv,1,places=5)

    def test_physical_stokes_cone(self):
        m = mueller_mixture(self.parcels,self.sample,self.mu,time_convention="-").phase_matrix_sr_inv
        # Deterministic fully and partly polarized input states in scattering plane.
        rng = np.random.default_rng(42)
        for vector in rng.normal(size=(30,3)):
            vector /= np.linalg.norm(vector)
            for degree in (0.,.5,1.):
                s = np.einsum("ijn,j->in",m,np.r_[1.,degree*vector])
                self.assertTrue(np.all(s[0]>=-1e-14))
                self.assertTrue(np.all(np.linalg.norm(s[1:],axis=0)<=s[0]+1e-12))

    def test_time_convention_and_single_angle_shape(self):
        previous = miepython.get_time_convention()
        a = mueller_mixture(self.parcels,self.sample,[.3],time_convention="+")
        b = mueller_mixture(self.parcels,self.sample,[.3],time_convention="-")
        self.assertEqual(a.phase_matrix_sr_inv.shape,(4,4,1))
        self.assertGreater(abs(a.phase_matrix_sr_inv[2,3,0]),1e-8)
        sign = np.ones((4,4,1))
        sign[2,3] = sign[3,2] = -1
        np.testing.assert_allclose(a.phase_matrix_sr_inv,b.phase_matrix_sr_inv*sign,atol=1e-14)
        self.assertEqual(miepython.get_time_convention(),previous)

    def test_reject_invalid_inputs(self):
        with self.assertRaises(ValueError):
            mueller_mixture([],self.sample,[0.],time_convention="+")
        with self.assertRaises(ValueError):
            mueller_mixture(self.parcels,self.sample,[1.1],time_convention="+")
        with self.assertRaises(ValueError):
            mueller_mixture(self.parcels,self.sample,[0.],time_convention="implicit")
