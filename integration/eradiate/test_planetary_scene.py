"""Native spherical geometry and transport admission; synthetic inputs only."""
import unittest
import numpy as np
from dustphysics.imaging import select_polarized_variant, CPU_VARIANT, render_stokes
from dustphysics.planetary_scene import _radial_volume, spherical_scene


class SphericalSceneTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from os import environ
        select_polarized_variant(environ.get('DUSTPHYSICS_TEST_VARIANT', CPU_VARIANT))

    def test_radial_field(self):
        import mitsuba as mi
        volume = _radial_volume([1.,2.], 10., 12.)
        for x, expected in ((9.,0.),(10.5,1.),(11.5,2.),(13.,0.)):
            it=mi.Interaction3f()
            it.p=[x,0,0]
            self.assertAlmostEqual(float(np.asarray(volume.eval_1(it)).item()),expected)

    def test_native_planet_with_clear_and_scattering_atmospheres(self):
        optics={"schema":"dustphysics.aerosol-optics.v1",
                "closure":"independent-homogeneous-spheres-unit-index-host",
                "spectral":[{"wavelength_m":550e-9,"absorption_m2_kg":0.,"scattering_m2_kg":0.}],
                "refractive_index_samples":[{"wavelength_m":550e-9,"n":1.5,"k":0.}]}
        snapshot={"schema":"dustphysics.spherical-scene.v1","radius_m":10.,"outer_radius_m":12.,
                  "particle_density_kg_m3":[0.,0.],
                  "spectral":[{"wavelength_m":550e-9,"gas_absorption_m_inv":[0.,0.],
                    "rayleigh_scattering_m_inv":[0.,0.],"surface_reflectance":.3,
                    "stellar_irradiance_w_m2_m":1.}],
                  "camera":{"origin_m":[0.,0.,30.],"target_m":[0.,0.,0.],"up":[0.,1.,0.],
                            "width":3,"height":3,"spp":4096,"fov_deg":10.},
                  "stellar_direction":[0.,0.,-1.]}
        clear=render_stokes(spherical_scene(snapshot,optics,0),seed=7,spp=4096)
        self.assertAlmostEqual(float(clear[1,1,0]),.3/np.pi,delta=.005)
        snapshot["spectral"][0]["rayleigh_scattering_m_inv"]=[.03,.02]
        hazy=render_stokes(spherical_scene(snapshot,optics,0),seed=8,spp=4096)
        self.assertTrue(np.isfinite(hazy).all())
        self.assertGreater(hazy[...,0].mean(),0.)

        # Native Mie phase plus native Rayleigh with a radial scattering-weight field.
        from dustphysics.aerosol import mass_optics
        from dustphysics.coupling import MaterialSample
        from dataclasses import asdict
        wave=550e-9
        rows,_,_=mass_optics({1e-7:1},2500,
            (MaterialSample(wave,1.5,.01),MaterialSample(600e-9,1.5,.01)))
        optics["spectral"][0]=asdict(rows[0])
        optics["population"]=[{"diameter_m":1e-7,"number_weight":1.}]
        optics["material"]={"density_kg_m3":2500}
        optics["refractive_index_samples"][0]["k"]=.01
        snapshot["particle_density_kg_m3"]=[1e-4,5e-5]
        snapshot["angular"]={"initial_intervals":16,"max_intervals":2048,"tolerance":.001}
        from unittest.mock import patch
        from dustphysics.scattering import mie_properties
        with patch("dustphysics.scattering.mie_properties",wraps=mie_properties) as solve:
            mixed_scene=spherical_scene(snapshot,optics,0)
            self.assertEqual(solve.call_count,1)
        mixed=render_stokes(mixed_scene,seed=9,spp=4096)
        self.assertTrue(np.isfinite(mixed).all())
        self.assertGreater(mixed[...,0].mean(),0.)
        optics["spectral"][0]["scattering_m2_kg"]*=2
        with self.assertRaisesRegex(ValueError,"disagrees with Mie population"):
            spherical_scene(snapshot,optics,0)
