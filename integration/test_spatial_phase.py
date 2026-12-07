import unittest
from math import pi,sqrt
import numpy as np
import mitsuba as mi
import miepython
from dustphysics.coupling import Parcel, MaterialSample, UniformGrid, spatial_optics
from dustphysics.scattering import SphereCase, mie_sphere
from dustphysics.spatial_phase import spatial_phase_medium, native_spatial_medium, compressed_spatial_phase_medium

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
        self.assertEqual(model.weight_bytes,16)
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
            spatial_phase_medium(self.parcels,self.grid,self.sample,**(self.options|{"max_weight_bytes":15}))

    def test_empty_medium(self):
        model = spatial_phase_medium([],self.grid,self.sample,**self.options)
        self.assertEqual(model.component_count,0)
        self.assertEqual(float(np.sum(model.volume.extinction)),0)
        self.assertEqual(model.phase,{"type":"isotropic"})

    def test_compressed_matches_exact_native_phase(self):
        exact = spatial_phase_medium(self.parcels,self.grid,self.sample,**self.options)
        compressed = compressed_spatial_phase_medium(self.parcels,self.grid,self.sample,
                    **(self.options|{"max_components":2,"max_weight_bytes":12}))
        self.assertEqual(compressed.component_count,2)
        self.assertEqual(compressed.weight_bytes,8)
        np.testing.assert_array_equal(exact.volume.extinction,compressed.volume.extinction)
        np.testing.assert_array_equal(exact.volume.albedo,compressed.volume.albedo)
        p0,p1 = mi.load_dict(exact.phase),mi.load_dict(compressed.phase)
        for i in (0,1):
            it = mi.MediumInteraction3f()
            it.p = [11+2*i,21,31]
            it.wi = [0,0,-1]
            for mu in np.linspace(-1,1,101):
                direction = [sqrt(max(0,1-mu*mu)),0,mu]
                a = float(p0.eval_pdf(mi.PhaseFunctionContext(),it,direction)[1])
                b = float(p1.eval_pdf(mi.PhaseFunctionContext(),it,direction)[1])
                self.assertAlmostEqual(a,b,places=6)

    def test_compressed_budget(self):
        with self.assertRaisesRegex(ValueError,"component budget"):
            compressed_spatial_phase_medium(self.parcels,self.grid,self.sample,
                **(self.options|{"max_components":1}))

    def test_sparse_support_crops_weights_without_changing_native_pdf(self):
        # Enlarge the empty domain but keep the original physical parcels
        # and grid spacing. No phase value in a scattering cell may change.
        baseline = spatial_phase_medium(self.parcels,self.grid,self.sample,**self.options)
        large_grid = UniformGrid(self.grid.origin_m,self.grid.spacing_m,(128,32,16))
        model = spatial_phase_medium(self.parcels,large_grid,self.sample,
                                    **(self.options|{"max_weight_bytes":16}))
        self.assertEqual(model.weight_bytes,16)
        self.assertLess(model.weight_bytes,4*128*32*16*2)
        p0,p1 = mi.load_dict(baseline.phase),mi.load_dict(model.phase)
        for x in (10.01,11.,11.99,12.01,13.,13.99):
            it = mi.MediumInteraction3f()
            it.p = [x,21,31]
            it.wi = [0,0,-1]
            for mu in np.linspace(-1,1,101):
                direction = [sqrt(max(0,1-mu*mu)),0,mu]
                a = float(p0.eval_pdf(mi.PhaseFunctionContext(),it,direction)[1])
                b = float(p1.eval_pdf(mi.PhaseFunctionContext(),it,direction)[1])
                self.assertEqual(a,b)
