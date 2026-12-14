import unittest
from math import exp, expm1, isclose
import mitsuba as mi
from dustphysics.coupling import UniformGrid, BulkOptics
from dustphysics.thermal import planck_wavelength, thermal_sources, native_source_volume


class ThermalVolumeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mi.set_variant("scalar_rgb")

    def test_native_source_values_and_isothermal_absorption_oracle(self):
        # Pure absorption: exact closed-form isothermal transfer, independent
        # of numerical transport. Native volume queries verify source storage
        # only; a native emission-capable solver must later match this oracle.
        grid=UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        w=10e-6
        t=300.
        cells={(0,0,0):[BulkOptics(w,.2,.2,0)],
               (0,0,1):[BulkOptics(w,1.4,1.4,0)]}
        sources=thermal_sources(grid,cells,{index:t for index in cells})
        native=native_source_volume(grid,sources,w)
        for index in ((0,0,0),(0,0,1),(1,1,1)):
            interaction=mi.Interaction3f()
            interaction.p=[.5*(i+.5) for i in index]
            expected=sources[index][w] if index in sources else 0.
            self.assertTrue(isclose(float(native.eval_1(interaction)),expected,rel_tol=1e-6,abs_tol=0))
        b=planck_wavelength(w,t)
        incoming=planck_wavelength(w,350.)
        tau=.5*(.2+1.4)
        exact=incoming*exp(-tau)-b*expm1(-tau)
        sequential=incoming
        for a in (.2,1.4):
            j=a*b
            sequential=sequential*exp(-a*.5)-(j/a)*expm1(-a*.5)
        self.assertAlmostEqual(sequential/exact,1.,places=13)
        self.assertAlmostEqual((b*exp(-tau)-b*expm1(-tau))/b,1.,places=13)

    def test_native_real_collision_source_grid(self):
        from dustphysics.thermal import native_collision_source_volume
        w=10e-6
        grid=UniformGrid((1.,2.,3.),(.5,.5,.5),(2,2,2))
        cells={(0,0,0):[BulkOptics(w,.2,.2,0.)],
               (1,0,0):[BulkOptics(w,2.,.5,1.5)],
               (0,1,0):[BulkOptics(w,1.,0.,1.)]}
        sources=thermal_sources(grid,cells,{index:300. for index in cells})
        native=native_collision_source_volume(grid,cells,sources,w)
        b=planck_wavelength(w,300.)
        for index,fraction in (((0,0,0),1.),((1,0,0),.25),
                               ((0,1,0),0.),((1,1,1),0.)):
            interaction=mi.Interaction3f()
            interaction.p=[o+.5*(i+.5) for o,i in zip(grid.origin_m,index)]
            self.assertTrue(isclose(float(native.eval_1(interaction)),fraction*b,
                                    rel_tol=1e-6,abs_tol=0.))
