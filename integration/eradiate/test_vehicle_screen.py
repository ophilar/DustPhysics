"""Analytic checks of the vehicle loading and matched-resource metrics."""
import unittest
from math import sqrt
import numpy as np
import mitsuba as mi
from benchmarks.vehicle_imaging import loading_cases,scale_loading,source_metrics
from dustphysics.coupling import UniformGrid, MaterialSample, Parcel
from dustphysics.spatial_phase import spatial_phase_medium


class VehicleScreenTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mi.set_variant("scalar_mono_polarized")

    def test_one_reference_loading_and_phase_invariance(self):
        rays=[{"name":"50m","spectrum":[{"wavelength_m":520e-9,"optical_depth":.02}]}]
        cases=loading_cases(rays,"50m",520e-9,[.1,1,3,10])
        np.testing.assert_allclose([c["factor"] for c in cases],[1,5,50,150,500])
        sample=MaterialSample(520e-9,1.5,.01)
        grid=UniformGrid((0,0,0),(1,1,1),(1,1,1))
        p=Parcel((.5,.5,.5),(0,0,0),1e-7,100)
        options=dict(initial_intervals=16,max_intervals=2048,tolerance=.001,
                     max_components=1,max_weight_bytes=0,time_convention="+")
        model=spatial_phase_medium([p],grid,sample,**options)
        scaled=scale_loading(model,50.)
        self.assertIs(scaled.phase,model.phase)
        self.assertIs(scaled.volume.albedo,model.volume.albedo)
        np.testing.assert_allclose(scaled.volume.extinction,50*model.volume.extinction,rtol=1e-7)
        independently_rebuilt=spatial_phase_medium([Parcel(p.position_m,p.velocity_m_s,
                                      p.diameter_m,50*p.multiplicity)],grid,sample,**options)
        np.testing.assert_allclose(scaled.volume.extinction,independently_rebuilt.volume.extinction,rtol=2e-7)

    def test_matched_resource_metrics_against_independent_scalar_calculation(self):
        dust=np.array([[[100.,80.,0.,0.]]])
        target=np.array([[[10.,0.,0.,0.]]])
        result=source_metrics(dust,target,target,[0,90])
        a,b=result["analyzers"]
        self.assertAlmostEqual(result["background_intensity_weighted_dolp"],.8,places=6)
        self.assertEqual(result["target_intensity_weighted_dolp"],0.)
        self.assertAlmostEqual(a["dust_rejected_fraction"],.1,places=6)
        self.assertAlmostEqual(b["dust_rejected_fraction"],.9,places=6)
        self.assertAlmostEqual(a["target_retained_fraction"],.5,places=6)
        i=100/105
        self.assertAlmostEqual(a["intensity_separation_squared_per_exposure_scale"],i,places=6)
        self.assertAlmostEqual(a["fixed_gain"],sqrt((25/92.5)/i),places=6)
        self.assertAlmostEqual(b["fixed_gain"],sqrt((25/12.5)/i),places=6)
        self.assertAlmostEqual(a["dual_gain"],sqrt((25/92.5+25/12.5)/i),places=6)
        self.assertAlmostEqual(a["intensity_separation_relative_to_clean"],sqrt(i/20),places=6)
        self.assertAlmostEqual(a["dual_separation_squared_increment_per_exposure_scale"],25/92.5+25/12.5-i,places=6)
        self.assertAlmostEqual(b["dual_gain"],a["dual_gain"],places=6)
        dark=source_metrics(np.zeros_like(dust),np.zeros_like(target),target,[0])["analyzers"][0]
        self.assertIsNone(dark["dual_gain"])
        self.assertIsNone(dark["dust_rejected_fraction"])
