"""Opt-in acceptance of the source-built native thermal emission extension."""
import os
import unittest
from math import exp
import numpy as np
import mitsuba as mi
from dustphysics.coupling import BulkOptics, UniformGrid
from dustphysics.imaging import polarized_scene, render_stokes, select_polarized_variant
from dustphysics.spatial_phase import SpatialPhaseModel
from dustphysics.thermal import thermal_sources, planck_wavelength
from dustphysics.transport import make_volume


@unittest.skipUnless(os.environ.get("DUSTPHYSICS_TEST_THERMAL_EMISSION")=="1",
                     "Requires reviewed source-built thermal kernel")
class NativeThermalEmissionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        select_polarized_variant(os.environ.get("DUSTPHYSICS_TEST_VARIANT",
                                               "scalar_mono_polarized"))

    def test_thermal_transport(self):
        w=10e-6
        grid=UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.5,.5,-1],target=[.5,.5,0],
                                       up=[0,1,0]) @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":131072}}
        scale=planck_wavelength(w,300.)
        def acquire(albedo, temperatures, environment, *, thermal=True):
            cells={(x,y,z):[BulkOptics(w,e,e*(1-albedo),e*albedo)]
                   for x in range(2) for y in range(2) for z,e in enumerate((.4,1.2))}
            model=SpatialPhaseModel(make_volume(grid,w,cells),
                                    {"type":"rayleigh_polarized"},1,0)
            kwargs={}
            if thermal:
                temp={i:temperatures[i[2]] for i in cells}
                sources=thermal_sources(grid,cells,temp)
                sources={i:{w:j[w]/scale} for i,j in sources.items()}
                kwargs={"thermal_cells":cells,"thermal_emissivity":sources}
            scene=polarized_scene(model,sensor=sensor,
                    objects={"environment":{"type":"constant","radiance":environment}},
                    max_depth=-1,**kwargs)
            return np.mean([render_stokes(scene,seed=seed,spp=131072)[0,0]
                            for seed in (42,43)],axis=0)
        t1,t2=exp(-.2),exp(-.6)
        for front,back in ((260.,340.),(340.,260.)):
            expected=((1-t1)*planck_wavelength(w,front)+
                      t1*(1-t2)*planck_wavelength(w,back))/scale
            np.testing.assert_allclose(acquire(0.,(front,back),0.),
                                       [expected,0,0,0],atol=.012,rtol=0)
        np.testing.assert_allclose(acquire(1.,(260.,340.),0.),0.,atol=1e-7)
        cold=acquire(.6,(300.,300.),1.,thermal=False)
        emission=acquire(.6,(300.,300.),0.)
        np.testing.assert_allclose(emission+cold,[1,0,0,0],atol=.015,rtol=0)
        np.testing.assert_allclose(acquire(.6,(300.,300.),1.),[1,0,0,0],
                                   atol=.015,rtol=0)
        print("Native thermal normalized Stokes:",emission.tolist())
