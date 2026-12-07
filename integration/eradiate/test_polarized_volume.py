"""Native Eradiate kernel admission test, isolated from standard Mitsuba.

A finite heterogeneous cube with orthogonal collimated illumination and
a one-pixel orthographic sensor tests actual volumetric Stokes transport.
The analytic reference is single scattering only, not a production solver.
"""
import unittest
from math import exp, pi

import mitsuba as mi
import numpy as np

from dustphysics.coupling import BulkOptics, MaterialSample, Parcel, UniformGrid
from dustphysics.polarization import mueller_mixture
from dustphysics.transport import make_volume, mitsuba_volumes


class PolarizedVolumeAdmission(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from os import environ
        from dustphysics.imaging import select_polarized_variant, CPU_VARIANT
        select_polarized_variant(environ.get("DUSTPHYSICS_TEST_VARIANT",CPU_VARIANT))

    def test_explicit_native_variant_admission(self):
        from os import environ
        from dustphysics.imaging import select_polarized_variant, CPU_VARIANT, CUDA_VARIANT
        selected = environ.get("DUSTPHYSICS_TEST_VARIANT",CPU_VARIANT)
        self.assertEqual(mi.variant(),selected)
        if selected==CUDA_VARIANT:
            import drjit as dr
            self.assertTrue(dr.has_backend(dr.JitBackend.CUDA))
            self.assertTrue(mi.is_cuda)
        elif CUDA_VARIANT not in mi.variants():
            with self.assertRaisesRegex(RuntimeError,"not built"):
                select_polarized_variant(CUDA_VARIANT)
        with self.assertRaises(ValueError):
            select_polarized_variant("scalar_rgb")
        self.assertEqual(mi.variant(),selected)

    def test_native_heterogeneous_single_scatter(self):
        wavelength = 550e-9
        grid = UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        extinction = (.15,.3)
        cells = {(x,y,z): [BulkOptics(wavelength,e,0,e)]
                 for x in range(2) for y in range(2)
                 for z,e in enumerate(extinction)}
        volume = make_volume(grid,wavelength,cells)
        transform = mi.ScalarTransform4f
        # Independent analytic optical-depth integral: illumination travels
        # +x from the side of the cube; the camera looks along +z from below.
        integral = sum(exp(-.5*e-.5*sum(extinction[:z]))*(1-exp(-.5*e))
                       for z,e in enumerate(extinction))

        nodes = np.linspace(-1,1,2049)
        parcels = [Parcel((0,0,0),(0,0,0),1e-7,100),
                   Parcel((0,0,0),(0,0,0),3e-7,5)]
        mixture = mueller_mixture(parcels,MaterialSample(wavelength,1.5,.01),
                                  nodes,time_convention="+")
        matrix = mixture.phase_matrix_sr_inv
        normalization = 2*pi*np.trapezoid(matrix[0,0],nodes)
        self.assertAlmostEqual(normalization,1,places=5)
        tabulated = mixture.eradiate_config()
        cases = [("rayleigh",{"type":"rayleigh_polarized"},3/(16*pi),1.),
                 ("mie",tabulated,matrix[0,0,1024]/normalization,
                  abs(matrix[1,0,1024]/matrix[0,0,1024]))]

        for name,phase,p11,dolp in cases:
            with self.subTest(phase=name):
                native_medium = mi.load_dict({"type":"eoheterogeneous",
                                              **mitsuba_volumes(volume),"phase":phase})
                scene = mi.load_dict({
                    "type":"scene",
                    "integrator":{"type":"stokes","nested":{"type":"eovolpath","max_depth":2}},
                    "sensor":{"type":"orthographic",
                              "to_world":transform.look_at(origin=[.5,.5,-1],
                                                           target=[.5,.5,0],up=[0,1,0])
                                         @ transform.scale([.005,.005,1]),
                              "film":{"type":"hdrfilm","width":1,"height":1,
                                      "rfilter":{"type":"box"}},
                              "sampler":{"type":"independent","sample_count":262144}},
                    "cube":{"type":"cube",
                            "to_world":transform.translate([.5,.5,.5]) @ transform.scale([.5,.5,.5]),
                            "bsdf":{"type":"null"},"interior":native_medium},
                    "sun":{"type":"directional","direction":[1,0,0],"irradiance":1.0},
                })
                result = np.asarray(mi.render(scene,seed=42,spp=262144))[0,0]
                channels = scene.integrator().aov_names()
                self.assertEqual(channels,[f"S{i}.{c}" for i in range(4) for c in "RGB"])
                stokes = result[-len(channels):].reshape(4,3)
                np.testing.assert_allclose(stokes, np.repeat(stokes[:,:1],3,axis=1),
                                           rtol=1e-5,atol=1e-7)
                i,q,u,v = stokes[:,0]
                expected = p11*integral
                self.assertTrue(np.all(np.isfinite(stokes)))
                self.assertGreater(i,0)
                actual_dolp = np.hypot(q,u)/i
                print(f"{name}: I={i}, reference={expected}, DoLP={actual_dolp}, "
                      f"reference DoLP={dolp}, Stokes={stokes[:,0].tolist()}")
                self.assertLess(abs(i/expected-1),.05)
                self.assertLess(abs(actual_dolp-dolp),.02)
                self.assertLess(abs(v/i),.01)
                self.assertLessEqual(np.linalg.norm([q,u,v]),i*1.0001)


    def test_spatial_mueller_blend(self):
        from math import sqrt
        import drjit as dr
        from dustphysics.spatial_phase import spatial_phase_medium
        sample = MaterialSample(550e-9,1.5,.01)
        grid = UniformGrid((0,0,0),(1,1,1),(2,1,1))
        parcels = [Parcel((.5,.5,.5),(0,0,0),1e-7,100),
                   Parcel((.5,.5,.5),(0,0,0),3e-7,5),
                   Parcel((1.5,.5,.5),(0,0,0),1e-7,10),
                   Parcel((1.5,.5,.5),(0,0,0),3e-7,50)]
        model = spatial_phase_medium(parcels,grid,sample,initial_intervals=16,
                                     max_intervals=2048,tolerance=1e-3,
                                     max_components=2,max_weight_bytes=8,
                                     time_convention="+",angular_grid="adaptive")
        self.assertEqual(model.component_count,2)
        phase = mi.load_dict(model.phase)
        self.assertIsNotNone(mi.load_dict({"type":"eoheterogeneous",
                                          **mitsuba_volumes(model.volume),"phase":phase}))
        for x in (.5,1.5):
            local = [p for p in parcels if p.position_m[0]==x]
            it = mi.MediumInteraction3f()
            it.p = [x,.5,.5]
            it.wi = [0,0,-1]
            it.sh_frame = mi.Frame3f(it.wi)
            for cosine in (-.75,-.3,0.,.25,.8):
                wo = mi.Vector3f(sqrt(1-cosine*cosine),0,cosine)
                reference = mueller_mixture(local,sample,[cosine],time_convention="+")
                matrix = reference.phase_matrix_sr_inv[:,:,0]
                axis = dr.normalize(dr.cross(-wo,it.wi))
                pin = dr.normalize(dr.cross(axis,-wo))
                pout = dr.normalize(dr.cross(axis,it.wi))
                expected = mi.mueller.rotate_mueller_basis(
                    mi.Spectrum(matrix.tolist()),-wo,pin,mi.mueller.stokes_basis(-wo),
                    it.wi,pout,mi.mueller.stokes_basis(it.wi))
                actual,pdf = phase.eval_pdf(mi.PhaseFunctionContext(None),it,wo)
                np.testing.assert_allclose(actual.numpy().squeeze(),
                                           expected.numpy().squeeze(),rtol=.003,atol=.0002)
                self.assertAlmostEqual(float(np.asarray(pdf).item()),float(matrix[0,0]),delta=.0002)
