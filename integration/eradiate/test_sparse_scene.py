"""Opt-in native sparse phase and LTE scene acceptance."""
import os
import unittest
from itertools import product
from math import exp
import numpy as np
import mitsuba as mi

from dustphysics.coupling import BulkOptics, MaterialSample, Parcel, UniformGrid
from dustphysics.imaging import polarized_scene, render_stokes, select_polarized_variant
from dustphysics.spatial_phase import SpatialPhaseModel, spatial_phase_medium
from dustphysics.transport import make_packed_volume, make_volume


@unittest.skipUnless(os.environ.get("DUSTPHYSICS_TEST_DYADIC_VOLUME")=="1",
                     "Requires experimental native dyadic volume")
class SparseSceneTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        select_polarized_variant(os.environ.get("DUSTPHYSICS_TEST_VARIANT","scalar_mono_polarized"))

    def test_spatial_mueller_weight_parity(self):
        sample=MaterialSample(550e-9,1.5,.01)
        grid=UniformGrid((0.,)*3,(.5,)*3,(4,)*3)
        counts={(1,(0,0,0)):{1e-7:100.,3e-7:5.},
                (0,(2,0,0)):{1e-7:10.,3e-7:50.}}
        parcels=[]
        for (level,cell),row in counts.items():
            scale=2**level
            for xyz in product(*(range(j*scale,(j+1)*scale) for j in cell)):
                for d,n in row.items():
                    parcels.append(Parcel(tuple((j+.5)*.5 for j in xyz),(0.,)*3,d,n/scale**3))
        args=dict(initial_intervals=16,max_intervals=2048,tolerance=1e-3,
                  max_components=2,max_weight_bytes=10000,time_convention="+",angular_grid="adaptive")
        sparse=spatial_phase_medium(counts,grid,sample,hierarchical=True,**args)
        dense=spatial_phase_medium(parcels,grid,sample,**args)
        self.assertEqual(sparse.component_count,dense.component_count)
        phases=[mi.load_dict(model.phase) for model in (sparse,dense)]
        for x in (.25,1.25):
            it=mi.MediumInteraction3f()
            it.p=mi.Point3f(x,.25,.25)
            it.wi=mi.Vector3f(0,0,-1)
            it.sh_frame=mi.Frame3f(it.wi)
            for cosine in (-.5,0.,.5):
                wo=mi.Vector3f((1-cosine**2)**.5,0,cosine)
                values=[phase.eval_pdf(mi.PhaseFunctionContext(None),it,wo) for phase in phases]
                for a,b in zip(*values):
                    np.testing.assert_allclose(np.asarray(a),np.asarray(b),rtol=1e-5,atol=1e-7)

    @unittest.skipUnless(os.environ.get("DUSTPHYSICS_TEST_THERMAL_EMISSION")=="1",
                         "Requires native thermal extension")
    def test_sparse_thermal_slab(self):
        grid=UniformGrid((0.,)*3,(.25,)*3,(4,)*3)
        w=10e-6
        leaves={(1,(0,0,0)):[BulkOptics(w,.4,.4,0.)],
                (1,(0,0,1)):[BulkOptics(w,1.2,1.2,0.)]}
        sources={(1,(0,0,0)):{w:.4*.5},(1,(0,0,1)):{w:1.2*1.5}}
        model=SpatialPhaseModel(make_packed_volume(grid,w,leaves),
                                {"type":"rayleigh_polarized"},1,0)
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.25,.25,-1],target=[.25,.25,0],up=[0,1,0])
                           @ tr.scale([.025,.025,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":131072}}
        args=dict(sensor=sensor,objects={"environment":{"type":"constant","radiance":0.}},
                  max_depth=-1,thermal_cells=leaves,thermal_emissivity=sources)
        with self.assertRaisesRegex(ValueError,"budget"):
            polarized_scene(model,max_sparse_transfer_bytes=143,**args)
        scene=polarized_scene(model,max_sparse_transfer_bytes=144,**args)
        expected=.5*(1-exp(-.2))+1.5*exp(-.2)*(1-exp(-.6))
        np.testing.assert_allclose(render_stokes(scene,seed=42,spp=131072)[0,0],
                                   [expected,0,0,0],rtol=0,atol=.012)
