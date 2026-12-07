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
        from os import environ
        from dustphysics.imaging import select_polarized_variant, CPU_VARIANT
        select_polarized_variant(environ.get("DUSTPHYSICS_TEST_VARIANT",CPU_VARIANT))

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
        self.assertAlmostEqual(a["background_rejected_fraction"],.1,places=6)
        self.assertAlmostEqual(b["background_rejected_fraction"],.9,places=6)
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
        self.assertIsNone(dark["background_rejected_fraction"])


    def test_thermal_source_superposition_and_clean_reference(self):
        from dustphysics.thermal import thermal_acquisition,planck_wavelength
        wavelength=10e-6
        h=np.array([[[.4,.1,0.,0.]]])
        target=np.array([[[.2,.04,0.,0.]]])
        clean=np.array([[[1.,0.,0.,0.]]])
        off,signal,clean_signal,clean_off,emitted=thermal_acquisition(
            wavelength,dust_k=293.15,environment_k=293.15,target_k=303.15,
            unit_boundary=h,unit_target=target,clean_unit_target=clean)
        ambient=planck_wavelength(wavelength,293.15)
        contrast=planck_wavelength(wavelength,303.15)-ambient
        np.testing.assert_allclose(off,[[[ambient,0.,0.,0.]]])
        np.testing.assert_allclose(signal,contrast*target)
        np.testing.assert_allclose(emitted,ambient*np.array([[[.6,-.1,0.,0.]]]))
        np.testing.assert_allclose(clean_off,off)
        expected_clean=contrast**2/(ambient+contrast/2)
        m=source_metrics(off,signal,clean_signal,[0],clean_background=clean_off)
        expected=(.2*contrast)**2/(ambient+.1*contrast)
        self.assertAlmostEqual(m["analyzers"][0]["intensity_separation_relative_to_clean"],
                               sqrt(expected/expected_clean),places=12)
        hot=thermal_acquisition(wavelength,dust_k=313.15,environment_k=293.15,
                                target_k=303.15,unit_boundary=h,unit_target=target,
                                clean_unit_target=clean)
        np.testing.assert_allclose(hot[0],ambient*h+hot[4],rtol=1e-12)


    def test_profile_refinement_preserves_domain_and_loading_reference(self):
        import json
        from pathlib import Path
        from benchmarks.vehicle_imaging import acquisition_profile
        config=json.loads(Path("benchmarks/vehicle-sightlines.json").read_text())
        original=UniformGrid(**config["grid"])
        fine,controls=acquisition_profile(config,"visible","confirm_grid")
        grid=UniformGrid(**fine["grid"])
        self.assertEqual(grid.origin_m,original.origin_m)
        self.assertEqual(tuple(n*h for n,h in zip(grid.shape,grid.spacing_m)),
                         tuple(n*h for n,h in zip(original.shape,original.spacing_m)))
        self.assertEqual(grid.cell_volume_m3,original.cell_volume_m3/8)
        self.assertEqual(fine["imaging"]["phase"]["max_weight_bytes"],
                         8*config["imaging"]["phase"]["max_weight_bytes"])
        self.assertEqual(controls["loading_selection"],[.1])
        self.assertEqual(fine["imaging"]["visible"]["seeds"],[101,102,103,104])
        self.assertEqual(config["imaging"]["visible"]["seeds"],[42,43,44,45])
        self.assertEqual(config["grid"]["spacing_m"],[.5,.5,.5])
        film,_=acquisition_profile(config,"visible","confirm_film")
        self.assertEqual(film["imaging"]["film_width"],16)
        self.assertEqual(film["imaging"]["film_height"],12)
