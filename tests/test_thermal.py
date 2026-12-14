import unittest
from math import pi
from scipy.integrate import quad
from scipy.constants import Stefan_Boltzmann
from dustphysics.coupling import UniformGrid, BulkOptics
from dustphysics.thermal import planck_wavelength, thermal_sources


class ThermalSourceTests(unittest.TestCase):
    def test_blackbody_integral_against_stefan_boltzmann(self):
        # Integrate in micrometres only for well-conditioned quadrature;
        # the integrand converts the per-metre spectral radiance to per-µm.
        for t in (250.,300.,450.):
            flux,error=quad(lambda u: pi*1e-6*planck_wavelength(u*1e-6,t),
                            1e-4,1e5,epsabs=1e-5,points=[1,5,10,20,50,100,1000])
            self.assertAlmostEqual(flux/(Stefan_Boltzmann*t**4),1.,places=7)

    def test_absorption_not_extinction(self):
        grid=UniformGrid((0,0,0),(1,1,1),(2,1,1))
        w=10e-6
        cells={(0,0,0):[BulkOptics(w,5,2,3)],(1,0,0):[BulkOptics(w,5,0,5)]}
        result=thermal_sources(grid,cells,{(0,0,0):300.,(1,0,0):300.})
        self.assertEqual(result[(0,0,0)][w],2*planck_wavelength(w,300.))
        self.assertEqual(result[(1,0,0)][w],0.)
        with self.assertRaisesRegex(ValueError,"match"):
            thermal_sources(grid,cells,{(0,0,0):300.})

    def test_wien_limit_and_invalid_inputs(self):
        self.assertEqual(planck_wavelength(1e-9,300.),0.)
        self.assertGreater(planck_wavelength(10e-6,350.),planck_wavelength(10e-6,300.))
        for w,t in ((0.,300.),(1e-5,0.),(1e-5,float("nan"))):
            with self.assertRaises(ValueError):
                planck_wavelength(w,t)


    def test_adjacent_temperature_contrast(self):
        from math import nextafter,inf
        from decimal import Decimal,localcontext
        from dustphysics.thermal import planck_contrast
        hot=nextafter(300.,inf)
        for wave in (5e-7,10e-6,1e-3):
            with localcontext() as ctx:
                ctx.prec=80
                w=Decimal.from_float(wave)
                h,c,k=Decimal("6.62607015e-34"),Decimal(299792458),Decimal("1.380649e-23")
                def reference(t):
                    return 2*h*c*c/(w**5*((h*c/(k*w*Decimal.from_float(t))).exp()-1))
                exact=float(reference(hot)-reference(300.))
            actual=planck_contrast(wave,hot,300.)
            self.assertGreater(actual,0.)
            self.assertAlmostEqual(actual/exact,1.,places=11)
            self.assertEqual(planck_contrast(wave,300.,hot),-actual)
            self.assertEqual(planck_contrast(wave,300.,300.),0.)


    def test_isothermal_reuses_radiance_without_mutating_boundary(self):
        import numpy as np
        from dustphysics.thermal import isothermal_cloud_acquisition,isothermal_emission_from_boundary_response
        w=1e-5
        boundary=np.array([[.5,.01,-.02,.03],[1.,0.,0.,0.]])
        original=boundary.copy()
        observed,clean,emitted=isothermal_cloud_acquisition(w,dust_k=300.,environment_k=350.,unit_boundary=boundary)
        np.testing.assert_array_equal(boundary,original)
        np.testing.assert_array_equal(emitted,isothermal_emission_from_boundary_response(w,300.,boundary))
        np.testing.assert_allclose(observed,emitted+planck_wavelength(w,350.)*boundary,rtol=1e-13,atol=0)
        np.testing.assert_allclose(clean[:,0],planck_wavelength(w,350.))
        with self.assertRaises(ValueError):
            isothermal_cloud_acquisition(w,dust_k=300.,environment_k=350.,unit_boundary=[1.,2.])

    def test_thermal_sources_share_passive_optical_contract(self):
        grid=UniformGrid((0,0,0),(1,1,1),(1,1,1))
        index=(0,0,0)
        w=10e-6
        for row in (BulkOptics(w,1.,.4,.4),BulkOptics(w,1.,2.,-1.)):
            with self.assertRaises(ValueError):
                thermal_sources(grid,{index:[row]},{index:300.})

    def test_opaque_thermal_boundary(self):
        from dustphysics.thermal import diffuse_thermal_boundary
        for emissivity in (0.,.25,1.):
            boundary=diffuse_thermal_boundary(emissivity,4.)
            self.assertEqual(boundary["bsdf"]["reflectance"],1-emissivity)
            self.assertEqual(boundary.get("emitter",{}).get("radiance",0.),4*emissivity)
        self.assertNotIn("emitter",diffuse_thermal_boundary(.5,0.))
        for emissivity,radiance in ((-.1,1.),(1.1,1.),(.5,-1.),(.5,float("inf"))):
            with self.assertRaises(ValueError):
                diffuse_thermal_boundary(emissivity,radiance)

    def test_isothermal_signed_cloud_contrast_reversal(self):
        import numpy as np
        from dustphysics.thermal import isothermal_cloud_acquisition
        w=10e-6
        # Analytic absorbing sightline; no scattered contribution.
        t=.2
        unit=np.array([[[t,0.,0.,0.]]])
        ambient=300.
        for dust in (260.,300.,340.):
            observed,clean,emitted=isothermal_cloud_acquisition(
                w,dust_k=dust,environment_k=ambient,unit_boundary=unit)
            B=planck_wavelength(w,dust)
            J=planck_wavelength(w,ambient)
            self.assertAlmostEqual(observed[0,0,0]/(J*t+B*(1-t)),1.,places=13)
            self.assertAlmostEqual(emitted[0,0,0]/(B*(1-t)),1.,places=13)
            self.assertEqual(np.sign(observed[0,0,0]-clean[0,0,0]),np.sign(dust-ambient))
            np.testing.assert_array_equal(observed[...,1:],0.)

    def test_real_collision_source_expected_value(self):
        from math import exp
        from dustphysics.thermal import collision_source_radiances
        w=10e-6
        index=(0,0,0)
        grid=UniformGrid((0,0,0),(1,1,1),(1,1,1))
        for e,a in ((0.,0.),(.3,.3),(2.,.5),(2.,0.)):
            cells={index:[BulkOptics(w,e,a,e-a)]}
            sources=thermal_sources(grid,cells,{index:300.})
            value=collision_source_radiances(cells,sources,w)[index]
            b=planck_wavelength(w,300.)
            self.assertAlmostEqual(value/b,a/e if e else 0.,places=14)
            # Independent integration of the direct source along a unit
            # flight, including survival and the event density beta_ext.
            expected,_=quad(lambda s:a*b*exp(-e*s),0.,1.)
            actual,_=quad(lambda s:e*exp(-e*s)*value,0.,1.)
            self.assertAlmostEqual(actual/b,expected/b,places=14)
        cells={index:[BulkOptics(w,2.,0.,2.)]}
        with self.assertRaisesRegex(ValueError,"Nonabsorbing"):
            collision_source_radiances(cells,{index:{w:1.}},w)
        with self.assertRaisesRegex(ValueError,"match"):
            collision_source_radiances(cells,{},w)
