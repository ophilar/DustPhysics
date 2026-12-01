import unittest
import numpy as np
from dustphysics.scattering import SphereCase
from dustphysics.cluster_reference import rotational_average
from benchmarks.cluster_statistics import rotational_ensemble_moments


class ClusterStatisticsTests(unittest.TestCase):
    def setUp(self):
        self.case=SphereCase(1e-7,5.5e-7,1.5,.01)
        self.configurations=np.array([
            [[0,0,0],[2.5e-7,0,0],[0,3e-7,0]],
            [[-1e-7,0,0],[0,2.5e-7,0],[0,0,3.5e-7]]])

    def test_direct_orientation_quadrature(self):
        mu=np.array([-.9,.1,.8,1.])
        inc,total,field,diffuse=rotational_ensemble_moments(
            self.case,self.configurations,mu,max_pairs=6)
        z,w=np.polynomial.legendre.leggauss(48)
        phi=np.arange(96)*2*np.pi/96
        directions=np.stack(np.broadcast_arrays(
            np.sqrt(1-z[:,None]**2)*np.cos(phi),
            np.sqrt(1-z[:,None]**2)*np.sin(phi),
            z[:,None]+np.zeros_like(phi)),axis=-1)
        dots=np.einsum("...j,rnj->r...n",directions,self.configurations)
        for i,cosine in enumerate(mu):
            q=2*np.pi/self.case.wavelength_m*np.sqrt(2*(1-cosine))
            amplitudes=np.exp(1j*q*dots).sum(axis=-1)
            average=lambda a: np.sum(w*a.mean(axis=(0,2)))/2
            expected_total=average(abs(amplitudes)**2)
            expected_field=abs(average(amplitudes))**2
            single=inc[i]/3
            self.assertAlmostEqual(total[i]/single,expected_total,places=10)
            self.assertAlmostEqual(field[i]/single,expected_field,places=10)
            self.assertAlmostEqual(diffuse[i]/single,expected_total-expected_field,places=10)
        np.testing.assert_allclose(total,field+diffuse,rtol=1e-12)
        self.assertAlmostEqual(total[-1]/inc[-1],3)
        self.assertAlmostEqual(diffuse[-1]/inc[-1],0,places=12)
        self.assertTrue(np.all(diffuse>=0))

    def test_centered_single_sphere_has_no_fluctuations(self):
        mu=np.linspace(-1,1,11)
        inc,total,field,diffuse=rotational_ensemble_moments(
            self.case,[[[0,0,0]]],mu,max_pairs=0)
        np.testing.assert_allclose(total,inc)
        np.testing.assert_allclose(field,inc)
        np.testing.assert_allclose(diffuse,0,atol=1e-28)

    def test_pair_budget_is_global_and_geometry_is_checked(self):
        with self.assertRaisesRegex(ValueError,"pair budget"):
            rotational_ensemble_moments(self.case,self.configurations,[0.],max_pairs=5)
        invalid=self.configurations.copy()
        invalid[1,1]=invalid[1,0]
        with self.assertRaisesRegex(ValueError,"non-overlapping"):
            rotational_ensemble_moments(self.case,invalid,[0.],max_pairs=6)

    def test_finite_size_screen_preserves_independent_batches(self):
        from benchmarks.cluster_statistics import finite_size_experiment
        options=dict(counts=(2,),fractions=(.05,),seeds=(1,2),replicates=2,
                     max_attempts=1000,max_total_pairs=12,coarse_points=129,max_points=257,
                     quadrature_tolerance=.01)
        report=finite_size_experiment(self.case,**options)
        self.assertEqual(report["pair_budget_charged"],12)
        row=report["results"][0]
        self.assertEqual([b["seed"] for b in row["batches"]],[1,2])
        for batch in row["batches"]:
            fine=batch["angular_history"][-1]
            self.assertAlmostEqual(fine["total"],fine["mean_field"]+fine["diffuse"],places=11)
        options["max_total_pairs"]=11
        with self.assertRaisesRegex(ValueError,"pair budget"):
            finite_size_experiment(self.case,**options)

    def test_nested_refinement_matches_full_grid_and_exhaustion_fails(self):
        from benchmarks.cluster_statistics import finite_size_experiment
        from dustphysics.scattering import mie_cross_sections
        options=dict(counts=(2,),fractions=(.05,),seeds=(1,2),replicates=2,
                     max_attempts=1000,max_total_pairs=100,coarse_points=5,
                     max_points=257,quadrature_tolerance=.002)
        report=finite_size_experiment(self.case,**options)
        for batch in report["results"][0]["batches"]:
            self.assertGreater(len(batch["angular_history"]),2)
            fine=batch["angular_history"][-1]
            source=batch["source"]
            centers=np.array([r["centers_m"] for r in source["replicates"]])-source["side_m"]/2
            mu=np.linspace(-1,1,fine["angular_points"])
            values=rotational_ensemble_moments(self.case,centers,mu,max_pairs=2)
            norm=2*np.pi/(2*mie_cross_sections(self.case)[0][2])
            expected=[norm*np.trapezoid(v,mu) for v in values]
            np.testing.assert_allclose([fine[k] for k in ("incoherent","total","mean_field","diffuse")],
                                       expected,rtol=1e-12,atol=1e-12)
        options.update(max_points=9,quadrature_tolerance=1e-12)
        with self.assertRaisesRegex(ArithmeticError,"Angular quadrature budget exceeded"):
            finite_size_experiment(self.case,**options)
