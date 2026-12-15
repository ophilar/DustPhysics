"""Opt-in native point-query and transport admission for the sparse candidate."""
import os
import unittest
from itertools import product
from math import exp

import mitsuba as mi
import numpy as np

from dustphysics.coupling import BulkOptics, UniformGrid
from dustphysics.imaging import native_polarized_scene, render_stokes, select_polarized_variant
from dustphysics.transport import make_packed_volume, make_volume, mitsuba_volumes, native_sparse_volume


@unittest.skipUnless(os.environ.get("DUSTPHYSICS_TEST_DYADIC_VOLUME") == "1",
                     "Requires reviewed source-built dyadic volume candidate")
class NativeDyadicVolumeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        select_polarized_variant(os.environ.get("DUSTPHYSICS_TEST_VARIANT",
                                               "scalar_mono_polarized"))

    def native_pair(self, grid, leaves):
        w = 550e-9
        packed = make_packed_volume(grid,w,leaves)
        sparse = {name:native_sparse_volume(grid,packed.index,values,
                    max_transfer_bytes=max(1,len(packed.index.keys))*24)
                  for name,values in (("sigma_t",packed.extinction),("albedo",packed.albedo))}
        expanded = {}
        for (level,cell),rows in leaves.items():
            scale = 2**level
            for key in product(*(range(i*scale,(i+1)*scale) for i in cell)):
                expanded[key] = rows
        return sparse, mitsuba_volumes(make_volume(grid,w,expanded))

    def test_native_queries_match_dense_field(self):
        grid = UniformGrid((1.,-2.,3.),(.5,.25,.125),(4,4,4))
        w = 550e-9
        leaves = {(1,(0,0,0)):[BulkOptics(w,3.,2.,1.)],
                  (0,(2,1,1)):[BulkOptics(w,2.,0.,2.)],
                  (0,(3,3,3)):[BulkOptics(w,1.,1.,0.)]}
        sparse,dense = self.native_pair(grid,leaves)
        for name in sparse:
            for cell in product(*(range(n) for n in grid.shape)):
                point = [a+(i+.5)*h for a,i,h in zip(grid.origin_m,cell,grid.spacing_m)]
                it = mi.Interaction3f()
                it.p = mi.Point3f(*point)
                np.testing.assert_array_equal(np.asarray(sparse[name].eval_1(it)),
                                              np.asarray(dense[name].eval_1(it)))
            self.assertEqual(float(sparse[name].max()),float(dense[name].max()))
            self.assertEqual(float(sparse[name].min()),0.)
            it = mi.Interaction3f()
            it.p = mi.Point3f(3.,-1.5,3.125)
            self.assertEqual(float(np.asarray(sparse[name].eval_1(it)).item()),0.)
        vacuum,_ = self.native_pair(grid,{})
        it = mi.Interaction3f()
        it.p = mi.Point3f(1.25,-1.75,3.25)
        self.assertEqual(float(np.asarray(vacuum["sigma_t"].eval_1(it)).item()),0.)

    def test_native_absorption_and_polarized_scattering(self):
        grid = UniformGrid((0.,)*3,(.25,)*3,(4,)*3)
        w = 550e-9
        transform = mi.ScalarTransform4f
        sensor = {"type":"orthographic",
                  "to_world":transform.look_at(origin=[.25,.25,-1],target=[.25,.25,0],up=[0,1,0])
                             @ transform.scale([.025,.025,1]),
                  "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                  "sampler":{"type":"independent","sample_count":131072}}
        for albedo in (0., .8):
            leaves = {(1,(0,0,0)):[BulkOptics(w,.4,.4*(1-albedo),.4*albedo)]}
            leaves.update({(0,(x,y,z)):[BulkOptics(w,1.2,1.2*(1-albedo),1.2*albedo)]
                           for x,y,z in product(range(2),range(2),(2,3))})
            sparse,dense = self.native_pair(grid,leaves)
            images = []
            for volumes in (sparse,dense):
                interior = {"type":"eoheterogeneous",**volumes,"phase":{"type":"rayleigh_polarized"}}
                light = ({"type":"constant","radiance":1.} if albedo == 0. else
                         {"type":"directional","direction":[1,0,0],"irradiance":1.})
                scene = native_polarized_scene(sensor=sensor,max_depth=-1,objects={
                    "dust":{"type":"cube","to_world":transform.translate([.5,.5,.5])
                            @ transform.scale([.5,.5,.5]),"bsdf":{"type":"null"},
                            "interior":interior},"light":light})
                images.append(np.mean([render_stokes(scene,seed=seed,spp=131072)[0,0]
                                       for seed in (42,43)],axis=0))
            np.testing.assert_allclose(images[0],images[1],rtol=0,atol=.005)
            if albedo == 0.:
                np.testing.assert_allclose(images[0],[exp(-.8),0,0,0],rtol=0,atol=.005)
            else:
                self.assertGreater(images[0][0],0.)
                self.assertGreater(np.hypot(*images[0][1:3]),0.)

    def test_precomputed_majorant_point_and_transport_parity(self):
        from dustphysics.transport import native_packed_extremum
        grid=UniformGrid((0.,)*3,(.125,)*3,(8,)*3)
        w=550e-9
        leaves={(1,(0,0,0)):[BulkOptics(w,.4,.4,0.)],
                (1,(0,0,3)):[BulkOptics(w,1.2,1.2,0.)]}
        packed=make_packed_volume(grid,w,leaves)
        volumes=mitsuba_volumes(packed,max_sparse_transfer_bytes=96)
        extinction=volumes["sigma_t"]
        local=native_packed_extremum(packed,extinction,(4,4,4),
                                    max_bytes=256,max_overlaps=1000)
        points=[np.float32(i/8) for i in range(9)]
        points=sorted(set(float(x) for p in points for x in
                      (p,np.nextafter(p,np.float32(-np.inf)),
                       np.nextafter(p,np.float32(np.inf))) if 0<=x<1))
        for point in product(points,repeat=3):
            it=mi.Interaction3f()
            it.p=mi.Point3f(*point)
            lo,hi=local.eval_1(it)
            e=float(np.asarray(extinction.eval_1(it)).item())
            self.assertLessEqual(float(np.asarray(lo).item()),e)
            self.assertGreaterEqual(float(np.asarray(hi).item()),e)
        it=mi.Interaction3f()
        it.p=mi.Point3f(.875,.875,.5)
        self.assertEqual(float(np.asarray(local.eval_1(it)[1]).item()),0.)
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.125,.125,-1],target=[.125,.125,0],up=[0,1,0])
                           @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":131072}}
        for extrema in ({},{"extremum":local}):
            interior={"type":"eoheterogeneous",**volumes,
                      "phase":{"type":"rayleigh_polarized"},**extrema}
            scene=native_polarized_scene(sensor=sensor,max_depth=-1,objects={
                "dust":{"type":"cube","to_world":tr.translate([.5,.5,.5]) @ tr.scale([.5,.5,.5]),
                        "bsdf":{"type":"null"},"interior":interior},
                "light":{"type":"constant","radiance":1.}})
            np.testing.assert_allclose(render_stokes(scene,seed=42,spp=131072)[0,0],
                                       [exp(-.4),0,0,0],rtol=0,atol=.008)

    def test_sparse_majorant_scene_builder(self):
        from dustphysics.imaging import polarized_scene
        from dustphysics.spatial_phase import SpatialPhaseModel
        grid=UniformGrid((0.,)*3,(.125,)*3,(8,)*3)
        w=550e-9
        leaves={(1,(0,0,0)):[BulkOptics(w,.4,.4,0.)],
                (1,(0,0,3)):[BulkOptics(w,1.2,1.2,0.)]}
        model=SpatialPhaseModel(make_packed_volume(grid,w,leaves),
                               {"type":"rayleigh_polarized"},1,0)
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.125,.125,-1],target=[.125,.125,0],up=[0,1,0])
                           @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":131072}}
        options=dict(sensor=sensor,max_depth=-1,objects={"light":{"type":"constant","radiance":1.}},
                     max_sparse_transfer_bytes=96)
        spec={"resolution":[4,4,4],"max_bytes":256,"max_overlaps":1000}
        scene=polarized_scene(model,sparse_majorant=spec,**options)
        np.testing.assert_allclose(render_stokes(scene,seed=42,spp=131072)[0,0],
                                   [exp(-.4),0,0,0],rtol=0,atol=.008)
        with self.assertRaisesRegex(ValueError,"budget"):
            polarized_scene(model,sparse_majorant={**spec,"max_bytes":255},**options)
