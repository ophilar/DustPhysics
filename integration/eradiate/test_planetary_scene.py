"""Native spherical geometry and transport admission; synthetic inputs only."""
import unittest
import numpy as np
from dustphysics.imaging import select_polarized_variant, CPU_VARIANT, render_stokes
from dustphysics.planetary_scene import _radial_volume, spherical_scene


class SphericalSceneTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        select_polarized_variant(CPU_VARIANT)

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
