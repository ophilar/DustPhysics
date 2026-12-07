import unittest
import numpy as np
import mitsuba as mi
from dustphysics.cloud_acquisition import cloud_maps,integrate_stokes
from dustphysics.thermal import isothermal_cloud_acquisition

class CloudAcquisitionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from os import environ
        from dustphysics.imaging import select_polarized_variant, CPU_VARIANT
        select_polarized_variant(environ.get("DUSTPHYSICS_TEST_VARIANT",CPU_VARIANT))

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


    def test_directional_external_scattering_is_zero_without_scatterers(self):
        from dustphysics.coupling import BulkOptics,UniformGrid
        from dustphysics.imaging import polarized_scene,render_stokes
        from dustphysics.spatial_phase import SpatialPhaseModel
        from dustphysics.transport import make_volume
        wave=10e-6
        grid=UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.5,.5,-1],target=[.5,.5,0],
                    up=[0,1,0]) @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":4096}}
        objects={"source":{"type":"directional","direction":[1,0,0],"irradiance":1.}}
        def image(extinction,albedo,depth,spp,*,sources=objects,hide_emitters=False):
            cells={(x,y,z):[BulkOptics(wave,extinction,extinction*(1-albedo),extinction*albedo)]
                   for x in range(2) for y in range(2) for z in range(2)}
            model=SpatialPhaseModel(make_volume(grid,wave,cells),{"type":"rayleigh_polarized"},1,0)
            scene=polarized_scene(model,sensor=sensor,objects=sources,max_depth=depth,
                                  hide_emitters=hide_emitters)
            return render_stokes(scene,seed=42,spp=spp)
        np.testing.assert_array_equal(image(0.,0.,-1,4096),0.)
        np.testing.assert_array_equal(image(.2,0.,-1,4096),0.)
        scatter=image(.2,1.,2,262144)
        # 90 degree single scattering from the directional source:
        # integral through a unit slab, side illumination distance .5 m.
        expected=3/(16*np.pi)*np.exp(-.1)*(1-np.exp(-.2))
        self.assertAlmostEqual(float(scatter[0,0,0]),expected,delta=.06*expected)
        # At exact 90 degrees the theoretical Stokes state lies on the
        # physical cone boundary. Native float32 accumulation can place
        # it infinitesimally outside that cone. Verify the native result
        # directly against the analytic polarization, rather than passing
        # roundoff into the strict instrument validator.
        intensity,q,u,v=scatter[0,0]
        np.testing.assert_allclose(abs(q),intensity,rtol=2e-6,atol=0.)
        np.testing.assert_allclose([u,v],0.,rtol=0.,atol=2e-6*intensity)
        _,metrics=cloud_maps(np.array([[[intensity,np.copysign(intensity,q),0.,0.]]]),
                             np.zeros_like(scatter),[0,90])
        self.assertGreater(metrics["ideal_global_max_rejection_percent"],98.)

        from dustphysics.imaging import diffuse_environment
        diffuse={"environment":diffuse_environment(1.,1.,latitude_pixels=256)}
        np.testing.assert_array_equal(image(0.,0.,-1,4096,sources=diffuse,hide_emitters=True),0.)
        np.testing.assert_array_equal(image(3.,0.,-1,16384,sources=diffuse,hide_emitters=True),0.)
        for tau in (3.,10.):
            # In a conservative isotropic boundary field the total radiance
            # is exactly one and unpolarized at every optical depth.
            # Hidden direct contribution is exp(-tau) in the unit cube.
            scattered=image(tau,1.,-1,262144,sources=diffuse,hide_emitters=True)[0,0]
            expected=1-np.exp(-tau)
            self.assertAlmostEqual(float(scattered[0]),expected,delta=.04)
            self.assertLess(float(np.linalg.norm(scattered[1:])),.04)

        # Verify map orientation and native bitmap radiance without a medium.
        from dustphysics.imaging import polarized_scene
        empty=SpatialPhaseModel(make_volume(grid,wave,{}),{"type":"rayleigh_polarized"},1,0)
        for elevation,expected in ((1.,2.),(-1.,.5)):
            view={**sensor,"to_world":tr.look_at(origin=[-2,.5,.5],
                  target=[-1,.5,.5+elevation],up=[0,1,0]) @ tr.scale([.025,.025,1])}
            scene=polarized_scene(empty,sensor=view,objects={"environment":
                  diffuse_environment(2.,.5,latitude_pixels=256)},max_depth=-1)
            result=render_stokes(scene,seed=42,spp=4096)[0,0]
            np.testing.assert_allclose(result,[expected,0.,0.,0.],rtol=1e-5,atol=1e-6)


    def test_native_tracking_dense_heterogeneous_equilibrium(self):
        """Matched global/local transport against an exact conservative solution."""
        from time import perf_counter
        from dustphysics.coupling import BulkOptics,UniformGrid
        from dustphysics.imaging import polarized_scene,render_stokes
        from dustphysics.spatial_phase import SpatialPhaseModel
        from dustphysics.transport import make_volume
        wave=520e-9
        grid=UniformGrid((0,0,0),(.25,.25,.25),(4,4,4))
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.5,.5,-1],target=[.5,.5,0],
                                      up=[0,1,0]) @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":65536}}
        configurations={
            "global":{"extremum_resolution":[1,1,1],"use_rrt":False},
            "local_rrt":{"extremum_resolution":[4,4,4],"use_rrt":True},
        }
        for tau in (3.,10.):
            cells={(x,y,z):[BulkOptics(wave,tau*(.2 if z<2 else 1.8),0.,
                                      tau*(.2 if z<2 else 1.8))]
                   for x in range(4) for y in range(4) for z in range(4)}
            model=SpatialPhaseModel(make_volume(grid,wave,cells),
                                    {"type":"rayleigh_polarized"},1,0)
            expected=np.array([1-np.exp(-tau),0.,0.,0.])
            for name,tracking in configurations.items():
                start=perf_counter()
                scene=polarized_scene(model,sensor=sensor,
                    objects={"environment":{"type":"constant","radiance":1.}},
                    max_depth=-1,hide_emitters=True,tracking=tracking)
                build_seconds=perf_counter()-start
                start=perf_counter()
                # The optically thick conservative case has substantial path variance.
                spp=262144 if tau==10. else 65536
                seeds=(51,52,53,54) if tau==10. else (51,52)
                samples=np.array([render_stokes(scene,seed=seed,spp=spp)[0,0]
                                  for seed in seeds])
                elapsed=perf_counter()-start
                mean=samples.mean(axis=0)
                print("dense tracking",tau,name,"build_s",build_seconds,
                      "render_s",elapsed,"Stokes",mean.tolist(),
                      "replicates",samples.tolist(),flush=True)
                with self.subTest(tau=tau,tracking=name):
                    np.testing.assert_allclose(mean,expected,rtol=0.,atol=.06)

    def test_solar_weighting_before_polarization_ratio(self):
        # Oppositely polarized wavelengths: spectral weights must act
        # on Stokes before any rejection ratio is computed.
        s=np.array([[[[2.,2.,0.,0.]]],[[[2.,-2.,0.,0.]]]])
        weighted=integrate_stokes([1.,2.],s,[[3.],[1.]])[0]
        _,m=cloud_maps(weighted,np.zeros_like(weighted),[0,90])
        self.assertAlmostEqual(m["analyzers"][1]["rejection_percent"],75.)
        self.assertAlmostEqual(m["analyzers"][0]["rejection_percent"],25.)
