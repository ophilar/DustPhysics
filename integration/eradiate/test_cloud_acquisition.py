import unittest
import numpy as np
import mitsuba as mi
from dustphysics.cloud_acquisition import cloud_maps,integrate_stokes
from dustphysics.thermal import isothermal_cloud_acquisition

class CloudAcquisitionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mi.set_variant("scalar_mono_polarized")

    def test_selective_attenuation_and_equilibrium(self):
        s=np.array([[[10.,6.,0.,0.]]])
        zero=np.zeros_like(s)
        maps,metrics=cloud_maps(s,zero,[0,90])
        self.assertAlmostEqual(metrics["intensity_weighted_dolp"],.6)
        self.assertAlmostEqual(float(maps["linear_0"][0,0]),8.)
        self.assertAlmostEqual(float(maps["linear_90"][0,0]),2.)
        self.assertAlmostEqual(metrics["analyzers"][1]["contrast_ratio_after_half_throughput_normalization"],.4)
        self.assertAlmostEqual(float(maps["linear_90_selective_contrast"][0,0]),-6.)
        obs,clean,emitted=isothermal_cloud_acquisition(10e-6,dust_k=293.15,environment_k=293.15,
            unit_boundary=np.array([[[.4,.1,0.,0.]]]))
        np.testing.assert_array_equal(obs,clean)
        self.assertGreater(emitted[0,0,0],0)
        _,m=cloud_maps(obs,clean,[0,90])
        self.assertEqual(m["mean_absolute_cloud_contrast"],0.)
        self.assertEqual(m["intensity_weighted_dolp"],0.)

    def test_stokes_integration_cancels_opposite_polarizations(self):
        s=np.array([[[[2.,2.,0.,0.]]],[[[2.,-2.,0.,0.]]]])
        result=integrate_stokes([1.,2.],s,[[1.,0.],[1.,1.]])
        np.testing.assert_allclose(result[:,0,0,:],[[2.,0.,0.,0.],[1.,-1.,0.,0.]])


    def test_integrated_global_angle_and_raw_rejection(self):
        s=np.array([[[10.,6.,0.,0.],[10.,-6.,0.,0.]]])
        _,m=cloud_maps(s,np.zeros_like(s),[0,90])
        self.assertEqual(m["unfiltered_radiance_sum"],20.)
        self.assertEqual(m["ideal_global_max_rejection_percent"],50.)
        self.assertIsNone(m["ideal_global_rejecting_angle_deg"])
        self.assertEqual(m["ideal_pixelwise_max_rejection_percent"],80.)
        for a in m["analyzers"]:
            self.assertAlmostEqual(a["rejection_percent"],50.)
            self.assertAlmostEqual(a["selective_rejection_percentage_points"],0.)
        _,p=cloud_maps(s[:,:1],np.zeros_like(s[:,:1]),[0,90])
        self.assertAlmostEqual(p["analyzers"][1]["rejection_percent"],80.)
        self.assertAlmostEqual(p["analyzers"][1]["selective_rejection_percentage_points"],30.)
        self.assertEqual(p["ideal_global_rejecting_angle_deg"],90.)
        _,zero=cloud_maps(np.zeros_like(s),np.zeros_like(s),[0])
        self.assertIsNone(zero["analyzers"][0]["rejection_percent"])
