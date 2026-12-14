"""Kirchhoff equilibrium complement with the native full-vector renderer."""
import unittest
from math import exp
import numpy as np
import mitsuba as mi
from dustphysics.coupling import BulkOptics, UniformGrid
from dustphysics.imaging import polarized_scene, render_stokes
from dustphysics.spatial_phase import SpatialPhaseModel
from dustphysics.thermal import planck_wavelength, isothermal_emission_from_boundary_response
from dustphysics.transport import make_volume


class IsothermalVolumeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from os import environ
        from dustphysics.imaging import select_polarized_variant, CPU_VARIANT
        select_polarized_variant(environ.get("DUSTPHYSICS_TEST_VARIANT",CPU_VARIANT))

    def test_heterogeneous_absorption_and_conservative_scattering(self):
        wavelength=10e-6
        temperature=293.15
        grid=UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.5,.5,-1],target=[.5,.5,0],
                                       up=[0,1,0]) @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":131072}}
        # All opaque faces are black and emit unit radiance in the
        # complement solve. Include a closed target to exercise its rear
        # and side boundary conditions, not only a vacuum environment.
        objects={"environment":{"type":"constant","radiance":1.},
                 "target":{"type":"cube",
                           "to_world":tr.translate([.5,.5,1.2]) @ tr.scale([.2,.2,.05]),
                           "bsdf":{"type":"diffuse","reflectance":0.},
                           "emitter":{"type":"area","radiance":1.}}}
        def acquire(albedo, ext, seed, spp):
            cells={(x,y,z):[BulkOptics(wavelength,e,e*(1-albedo),e*albedo)]
                   for x in range(2) for y in range(2) for z,e in enumerate(ext)}
            model=SpatialPhaseModel(make_volume(grid,wavelength,cells),
                                    {"type":"rayleigh_polarized"},1,0)
            scene=polarized_scene(model,sensor=sensor,objects=objects,max_depth=-1)
            return render_stokes(scene,seed=seed,spp=spp)[0,0]
        blackbody=planck_wavelength(wavelength,temperature)
        # Independent exact solution: heterogeneous absorbing layers.
        expected=1-exp(-.5*(.4+1.2))
        boundary=acquire(0.,(.4,1.2),42,131072)
        emitted=isothermal_emission_from_boundary_response(wavelength,temperature,boundary)/blackbody
        np.testing.assert_allclose(emitted,[expected,0,0,0],atol=.005,rtol=0.)
        # A lossless scattering medium generates no thermal photons.
        # Its unit equilibrium illumination must survive multiple scattering.
        conservative=np.mean([acquire(1.,(.4,1.2),seed,131072)
                              for seed in (42,43,44,45)],axis=0)
        zero=isothermal_emission_from_boundary_response(wavelength,temperature,conservative)/blackbody
        np.testing.assert_allclose(zero,0.,atol=.008,rtol=0.)
        mixed=np.mean([acquire(.6,(.4,1.2),seed,131072)
                       for seed in (42,43,44,45)],axis=0)
        thermal=isothermal_emission_from_boundary_response(wavelength,temperature,mixed)/blackbody
        # Every uncollided thermal photon contributes positive intensity;
        # scattering adds further paths. Analytic direct-emission lower
        # bound for this uniform-temperature, constant-albedo sightline.
        direct_lower_bound=(1-.6)*(1-exp(-.5*(.4+1.2)))
        self.assertGreaterEqual(thermal[0]+.008,direct_lower_bound)
        self.assertGreater(thermal[0],0.)
        self.assertLess(thermal[0],1.)
        self.assertLess(np.linalg.norm(thermal[1:]),thermal[0])
        print("Isothermal boundary complement:",{"pure_absorption":emitted.tolist(),
            "analytic_absorption":expected,"conservative_residual":zero.tolist(),
            "mixed_thermal":thermal.tolist()})

    def test_opaque_diffuse_surface_kirchhoff_balance(self):
        from dustphysics.imaging import native_polarized_scene
        from dustphysics.thermal import diffuse_thermal_boundary
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[0,0,-2],target=[0,0,0],up=[0,1,0])
                           @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":8192}}
        # A convex opaque cube under unit isotropic illumination. The
        # outgoing radiance is eps*B + (1-eps)*L_env in every direction.
        # All quantities here are normalized to the environmental radiance.
        for eps,blackbody in ((0.,1.),(.4,1.),(1.,1.),(.4,.5),(.4,1.5)):
            with self.subTest(emissivity=eps,blackbody=blackbody):
                objects={"environment":{"type":"constant","radiance":1.},
                         "surface":{"type":"cube",
                                    "to_world":tr.scale([.5,.5,.5]),
                                    **diffuse_thermal_boundary(eps,blackbody)}}
                scene=native_polarized_scene(sensor=sensor,objects=objects,max_depth=-1)
                value=render_stokes(scene,seed=53,spp=8192)[0,0]
                expected=eps*blackbody+(1-eps)
                np.testing.assert_allclose(value,[expected,0,0,0],rtol=0,atol=.025)
