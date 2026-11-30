import unittest
from math import pi,sqrt
import numpy as np
import mitsuba as mi
import miepython
from dustphysics.coupling import Parcel, MaterialSample, UniformGrid, spatial_optics
from dustphysics.scattering import SphereCase, mie_sphere
from dustphysics.spatial_phase import spatial_phase_medium, native_spatial_medium

class SpatialPhaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mi.set_variant("scalar_rgb")

    def setUp(self):
        self.grid = UniformGrid((10,20,30),(2,3,4),(3,1,1))
        self.sample = MaterialSample(550e-9,1.5,0.01)
        self.parcels = [Parcel((11,21,31),(0,0,0),1e-7,100),
                        Parcel((11,21,31),(0,0,0),3e-7,2),
                        Parcel((13,21,31),(0,0,0),2e-7,10),
                        Parcel((13,21,31),(0,0,0),3e-7,1)]
        self.options = dict(initial_intervals=16,max_intervals=1024,tolerance=1e-3,
                            max_components=3,max_weight_bytes=24)

    def test_native_local_pdf_and_optical_balance(self):
        model = spatial_phase_medium(self.parcels,self.grid,self.sample,**self.options)
        self.assertEqual(model.component_count,3)
        self.assertEqual(model.weight_bytes,24)
        phase = mi.load_dict(model.phase)
        for i in (0,1):
            cell = (i,0,0)
            local = [p for p in self.parcels if self.grid.cell(p.position_m)==cell]
            weights = []
            for p in local:
                r = p.diameter_m/2
                q = mie_sphere(SphereCase(r,self.sample.wavelength_m,self.sample.n,self.sample.k))
                weights.append(p.multiplicity*pi*r*r*q.scattering)
            it = mi.MediumInteraction3f()
            it.p = [11+2*i,21,31]
            it.wi = [0,0,-1]
            for mu in (-1.,-.45,0.,.77,1.):
                expected = sum(w*float(miepython.i_unpolarized(complex(self.sample.n,-self.sample.k),
                    pi*p.diameter_m/self.sample.wavelength_m,np.array([mu]),norm="one")[0])
                    for p,w in zip(local,weights))/sum(weights)
                _,actual = phase.eval_pdf(mi.PhaseFunctionContext(),it,[sqrt(1-mu*mu),0,mu])
                self.assertLess(abs(float(actual)-expected),0.001)
            row, = spatial_optics(local,self.grid,[self.sample])[cell]
            self.assertAlmostEqual(float(model.volume.extinction[0,0,i,0])/row.extinction_m_inv,1,places=6)
            self.assertAlmostEqual(float(model.volume.albedo[0,0,i,0]),row.scattering_m_inv/row.extinction_m_inv,places=6)
        self.assertEqual(float(model.volume.extinction[0,0,2,0]),0)
        self.assertIsNotNone(native_spatial_medium(self.parcels,self.grid,self.sample,**self.options))

    def test_explicit_budgets(self):
        with self.assertRaisesRegex(ValueError,"component budget"):
            spatial_phase_medium(self.parcels,self.grid,self.sample,**(self.options|{"max_components":2}))
        with self.assertRaisesRegex(ValueError,"weight budget"):
            spatial_phase_medium(self.parcels,self.grid,self.sample,**(self.options|{"max_weight_bytes":23}))

    def test_empty_medium(self):
        model = spatial_phase_medium([],self.grid,self.sample,**self.options)
        self.assertEqual(model.component_count,0)
        self.assertEqual(float(np.sum(model.volume.extinction)),0)
        self.assertEqual(model.phase,{"type":"isotropic"})
