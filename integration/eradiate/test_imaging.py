"""Exercise shared spatial Mie model, native full scattering and analyzer."""
import unittest
import numpy as np
import mitsuba as mi
from dustphysics.coupling import MaterialSample, Parcel, UniformGrid
from dustphysics.scattering import SphereCase, mie_cross_sections
from dustphysics.spatial_phase import spatial_phase_medium
from dustphysics.imaging import polarized_scene, render_stokes
from dustphysics.instrument import transmitted_intensity


class ImagingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from os import environ
        from dustphysics.imaging import select_polarized_variant, CPU_VARIANT
        select_polarized_variant(environ.get("DUSTPHYSICS_TEST_VARIANT",CPU_VARIANT))

    def test_multiple_scattering_and_target_acquisition(self):
        sample = MaterialSample(550e-9,1.5,.01)
        grid = UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        parcels = []
        for x in (.25,.75):
            for y in (.25,.75):
                for z in (.25,.75):
                    diameter = 1e-7 if z==.25 else 3e-7
                    cross,_ = mie_cross_sections(SphereCase(diameter/2,
                                                 sample.wavelength_m,sample.n,sample.k))
                    # Explicit illustrative extinction of 0.8 m^-1 per cell.
                    count = .8*grid.cell_volume_m3/cross[0]
                    parcels.append(Parcel((x,y,z),(0,0,0),diameter,count))
        options = dict(initial_intervals=16,max_intervals=2048,tolerance=1e-3,
                       max_components=2,max_weight_bytes=32,time_convention="+")
        dusty = spatial_phase_medium(parcels,grid,sample,**options)
        clean = spatial_phase_medium([],grid,sample,**options)
        tr = mi.ScalarTransform4f
        sensor = {"type":"orthographic",
                  "to_world":tr.look_at(origin=[.5,.5,-1],target=[.5,.5,0],up=[0,1,0])
                             @ tr.scale([.2,.2,1]),
                  "film":{"type":"hdrfilm","width":3,"height":3,"rfilter":{"type":"box"}},
                  "sampler":{"type":"independent","sample_count":32768}}
        def acquire(model, depth, *, sun, target, seed, spp=32768):
            objects = {"target":{"type":"rectangle",
                          "to_world":tr.translate([.5,.5,1.1])
                                     @ tr.rotate([0,1,0],180) @ tr.scale([.5,.5,1]),
                          "bsdf":{"type":"diffuse","reflectance":0.}}}
            if target:
                objects["target"]["emitter"] = {"type":"area","radiance":.1}
            if sun:
                objects["sun"] = {"type":"directional","direction":[1,0,0],"irradiance":1.}
            scene = polarized_scene(model,sensor=sensor,objects=objects,max_depth=depth)
            return render_stokes(scene,seed=seed,spp=spp)
        # Constant direct radiance has no sampling variance. Avoid accumulating
        # 32768 identical float32 film contributions (observed roundoff 2.58e-5).
        direct = acquire(clean,-1,sun=False,target=True,seed=42,spp=1024)
        np.testing.assert_allclose(direct[...,0],.1,atol=1e-5)
        np.testing.assert_allclose(direct[...,1:],0,atol=1e-7)

        single = acquire(dusty,2,sun=True,target=False,seed=42)
        off = acquire(dusty,-1,sun=True,target=False,seed=43)
        target = acquire(dusty,-1,sun=False,target=True,seed=44)
        on = acquire(dusty,-1,sun=True,target=True,seed=45)
        # Additional orders must contribute real positive scattered radiance.
        self.assertGreater(off[...,0].mean(),1.03*single[...,0].mean())
        self.assertGreater(target[...,0].mean(),.1*np.exp(-.8)*.97)
        self.assertLess(target[...,0].mean(),.1)
        # Source superposition with independent Monte Carlo realizations.
        np.testing.assert_allclose(on[...,0],off[...,0]+target[...,0],
                                   rtol=.07,atol=.002)
        np.testing.assert_allclose(on[...,1:],off[...,1:]+target[...,1:],
                                   atol=.003)
        for image in (off,on,target):
            self.assertTrue(np.all(np.linalg.norm(image[...,1:],axis=-1)
                                   <=image[...,0]+1e-7))
            a = transmitted_intensity(image,parallel=1.,perpendicular=0.,angle_rad=0.)
            b = transmitted_intensity(image,parallel=1.,perpendicular=0.,angle_rad=np.pi/2)
            np.testing.assert_allclose(a+b,image[...,0],rtol=2e-6,atol=1e-7)
        print("Native 3x3 polarized imaging:",{"single_scatter_mean_I":float(single[...,0].mean()),
              "all_orders_dust_mean_I":float(off[...,0].mean()),
              "target_only_mean_I":float(target[...,0].mean()),
              "combined_mean_I":float(on[...,0].mean()),
              "clean_target_mean_I":float(direct[...,0].mean())})
