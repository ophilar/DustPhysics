import unittest
from math import sqrt
from scipy.stats import t
from dustphysics.cloud_acquisition import rejection_precision


def batch(i, f):
    return {"unfiltered_radiance_sum":i,
            "analyzers":[{"angle_deg":0,"filtered_radiance_sum":f}]}


class CloudPrecisionTests(unittest.TestCase):
    def test_pooled_ratio_and_covariance(self):
        rows=[batch(2.,.8),batch(4.,1.2),batch(6.,3.),batch(8.,4.)]
        result=rejection_precision(rows,target_halfwidth_pp=.1)
        a,=result["analyzers"]
        fraction=9./20.
        influence=[100*(f-fraction*i)/5. for i,f in [(2,.8),(4,1.2),(6,3),(8,4)]]
        center=sum(influence)/4
        expected=sqrt(sum((v-center)**2 for v in influence)/3/4)
        self.assertAlmostEqual(a["rejection_percent"],55.)
        self.assertAlmostEqual(a["standard_error_pp"],expected)
        self.assertAlmostEqual(a["nominal_95_halfwidth_pp"],expected*t.ppf(.975,3))
        self.assertGreater(a["estimated_independent_batches"],4)

    def test_proportional_signal_cancels_shared_intensity_noise(self):
        a,=rejection_precision([batch(2.,1.),batch(8.,4.)],
                              target_halfwidth_pp=.1)["analyzers"]
        self.assertEqual(a["rejection_percent"],50.)
        self.assertEqual(a["standard_error_pp"],0.)
        self.assertIsNone(a["estimated_independent_batches"])

    def test_absolute_radiance_uncertainty_is_separate_from_rejection(self):
        result=rejection_precision([batch(2.,1.),batch(8.,4.)])
        p=result["unfiltered_radiance_sum_precision"]
        self.assertEqual(p["mean"],5.)
        self.assertAlmostEqual(p["standard_error"],3.)
        self.assertAlmostEqual(p["nominal_95_halfwidth"],3*t.ppf(.975,1))
        self.assertAlmostEqual(p["relative_nominal_95_halfwidth_percent"],60*t.ppf(.975,1))
        self.assertEqual(result["analyzers"][0]["standard_error_pp"],0.)
        empty=rejection_precision([batch(0.,0.),batch(0.,0.)])
        self.assertIsNone(empty["unfiltered_radiance_sum_precision"]["relative_nominal_95_halfwidth_percent"])

    def test_zero_signal_and_invalid_inputs(self):
        a,=rejection_precision([batch(0.,0.),batch(0.,0.)])["analyzers"]
        self.assertIsNone(a["rejection_percent"])
        with self.assertRaises(ValueError):
            rejection_precision([batch(1.,.5)])
        with self.assertRaises(ValueError):
            rejection_precision([batch(1.,1.1),batch(1.,.5)])


    def test_streamed_spectral_quadrature_matches_broadcast_reference(self):
        import numpy as np
        from dustphysics.cloud_acquisition import integrate_stokes
        rng=np.random.default_rng(42)
        wave=np.array([4e-7,5.2e-7,6.8e-7,8e-7])
        images=rng.normal(size=(4,3,5,4))
        response=rng.random((4,3))
        expected=np.trapezoid(images[:,None,...]*response[:,:,None,None,None],wave,axis=0)
        actual=integrate_stokes(wave,(frame for frame in images),response)
        np.testing.assert_allclose(actual,expected,rtol=1e-13,atol=1e-22)
        with self.assertRaises(ValueError):
            integrate_stokes(wave,iter(images[:3]),response)
        with self.assertRaises(ValueError):
            integrate_stokes(wave,iter([*images,images[0]]),response)



    def test_independent_confirmation_is_bounded_and_uses_radiance(self):
        from dustphysics.cloud_acquisition import independent_confirmation_batches
        kwargs=dict(rejection_halfwidth_pp=.1,radiance_relative_halfwidth_percent=5.,
                    min_batches=4,max_batches=64)
        quiet=[batch(5.,2.5)]*4
        noisy=[batch(2.,1.),batch(8.,4.),batch(2.,1.),batch(8.,4.)]
        self.assertEqual(independent_confirmation_batches([quiet],**kwargs)["confirmation_batches"],4)
        result=independent_confirmation_batches([quiet,noisy],**kwargs)
        self.assertEqual(result["confirmation_batches"],64)
        self.assertTrue(result["budget_limited_or_undefined"])
        empty=[batch(0.,0.)]*4
        self.assertTrue(independent_confirmation_batches([empty],**kwargs)["budget_limited_or_undefined"])



    def test_confirmation_selects_smallest_student_t_batch_count(self):
        from dustphysics.cloud_acquisition import independent_confirmation_batches
        from scipy.stats import t
        rows=[batch(9.,4.5),batch(11.,5.5),batch(9.,4.5),batch(11.,5.5)]
        decision=independent_confirmation_batches([rows],rejection_halfwidth_pp=.1,
            radiance_relative_halfwidth_percent=5.,min_batches=4,max_batches=256)
        n=decision["confirmation_batches"]
        sd_percent=100*sqrt(4/3)/10
        self.assertLessEqual(t.ppf(.975,n-1)*sd_percent/sqrt(n),5.)
        self.assertGreater(t.ppf(.975,n-2)*sd_percent/sqrt(n-1),5.)


    def test_spectral_pilot_preserves_paired_covariance(self):
        from dustphysics.cloud_acquisition import integrated_batch_metrics
        a=[dict(batch(i,i/2),seed=j) for j,i in enumerate((2.,8.,2.,8.))]
        b=[dict(batch(i,i/2),seed=j) for j,i in enumerate((8.,2.,8.,2.))]
        rows,=integrated_batch_metrics([1.,2.],[a,b],[[1.],[1.]])
        self.assertEqual([r["unfiltered_radiance_sum"] for r in rows],[5.]*4)
        self.assertEqual(rejection_precision(rows)["unfiltered_radiance_sum_precision"]["standard_error"],0.)
        with self.assertRaises(ValueError):
            integrated_batch_metrics([1.,2.],[a,b[::-1]],[[1.],[1.]])
