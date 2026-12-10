import unittest
from math import pi
import numpy as np
import miepython
from dustphysics.coupling import Parcel, MaterialSample, bulk_optics
from dustphysics.polarization import mueller_mixture
from dustphysics.phase import scattering_components

class MuellerTests(unittest.TestCase):
    def setUp(self):
        self.sample = MaterialSample(550e-9,1.5,0.01)
        self.parcels = [Parcel((0,0,0),(0,0,0),1e-7,100),
                        Parcel((0,0,0),(0,0,0),3e-7,5)]
        self.mu = np.linspace(-1,1,2049)

    def test_scalar_normalization_and_bulk_balance(self):
        model = mueller_mixture(self.parcels,self.sample,self.mu,time_convention="+")
        values = model.phase_matrix_sr_inv
        weighted = scattering_components(self.parcels,self.sample)
        expected = sum(w*miepython.i_unpolarized(complex(c.n,-c.k),
                    2*pi*c.radius_m/c.wavelength_m,self.mu,norm="one")
                    for c,w,g in weighted)/model.total_scattering_cross_section_m2
        np.testing.assert_allclose(values[0,0],expected,rtol=1e-12)
        self.assertAlmostEqual(2*pi*np.trapezoid(values[0,0],self.mu),1,places=5)
        self.assertAlmostEqual(2*pi*np.trapezoid(self.mu*values[0,0],self.mu),model.asymmetry,places=5)
        row, = bulk_optics(self.parcels,0.02,[self.sample])
        integral = 2*pi*np.trapezoid(model.differential_coefficient(.02)[0,0],self.mu)
        self.assertAlmostEqual(integral/row.scattering_m_inv,1,places=5)

    def test_physical_stokes_cone(self):
        m = mueller_mixture(self.parcels,self.sample,self.mu,time_convention="-").phase_matrix_sr_inv
        # Deterministic fully and partly polarized input states in scattering plane.
        rng = np.random.default_rng(42)
        for vector in rng.normal(size=(30,3)):
            vector /= np.linalg.norm(vector)
            for degree in (0.,.5,1.):
                s = np.einsum("ijn,j->in",m,np.r_[1.,degree*vector])
                self.assertTrue(np.all(s[0]>=-1e-14))
                self.assertTrue(np.all(np.linalg.norm(s[1:],axis=0)<=s[0]+1e-12))

    def test_time_convention_and_single_angle_shape(self):
        previous = miepython.get_time_convention()
        a = mueller_mixture(self.parcels,self.sample,[.3],time_convention="+")
        b = mueller_mixture(self.parcels,self.sample,[.3],time_convention="-")
        self.assertEqual(a.phase_matrix_sr_inv.shape,(4,4,1))
        self.assertGreater(abs(a.phase_matrix_sr_inv[2,3,0]),1e-8)
        sign = np.ones((4,4,1))
        sign[2,3] = sign[3,2] = -1
        np.testing.assert_allclose(a.phase_matrix_sr_inv,b.phase_matrix_sr_inv*sign,atol=1e-14)
        self.assertEqual(miepython.get_time_convention(),previous)

    def test_reject_invalid_inputs(self):
        with self.assertRaises(ValueError):
            mueller_mixture([],self.sample,[0.],time_convention="+")
        with self.assertRaises(ValueError):
            mueller_mixture(self.parcels,self.sample,[1.1],time_convention="+")
        with self.assertRaises(ValueError):
            mueller_mixture(self.parcels,self.sample,[0.],time_convention="implicit")


    def test_adaptive_mueller_against_independent_angular_grid(self):
        from time import perf_counter
        from dustphysics.polarization import (adaptive_mueller_config,
            refined_mueller_config,mueller_from_weights)
        from dustphysics.scattering import SphereCase,mie_cross_sections
        tolerance=.002
        # Include the strongly forward-peaked visible 5 um diameter and
        # LWIR absorption-band screening; values are illustrative indices.
        for wave,diameter,n,k in ((470e-9,5e-6,1.5,.01),
                                   (660e-9,1e-6,1.5,.01),
                                   (10e-6,5e-6,1.93,.472)):
            with self.subTest(wave=wave,diameter=diameter):
                case=SphereCase(diameter/2,wave,n,k)
                _,g=mie_cross_sections(case)
                weighted=[(case,1.,g)]
                configs={}
                for name,builder in (("uniform",refined_mueller_config),
                                     ("adaptive",adaptive_mueller_config)):
                    start=perf_counter()
                    config=builder(wave,weighted,64,65536,tolerance,time_convention="+")
                    elapsed=perf_counter()-start
                    nodes=np.fromstring(config["nodes"],sep=",")
                    configs[name]=(config,nodes,elapsed)
                # Non-nested independent reference samples; evaluate the
                # actual piecewise-linear interpolant used by the native table.
                mu=-np.cos(np.linspace(0.,pi,32770))
                reference=mueller_from_weights(wave,weighted,mu,time_convention="+")
                for name,(config,nodes,elapsed) in configs.items():
                    columns=np.array([np.fromstring(config[key],sep=",") for key in
                                      ("m11","m12","m22","m33","m34","m44")])
                    normalization=2*pi*np.trapezoid(columns[0],nodes)
                    interpolated=np.array([np.interp(mu,nodes,row) for row in columns])/normalization
                    expected=np.array([reference.phase_matrix_sr_inv[i,j] for i,j in
                                      ((0,0),(0,1),(1,1),(2,2),(2,3),(3,3))])
                    error=float(np.max(2*pi*np.trapezoid(abs(interpolated-expected),mu,axis=-1)))
                    print("Mueller grid",wave,diameter,name,"nodes",len(nodes),
                          "build_s",elapsed,"independent_L1",error,flush=True)
                    self.assertLessEqual(error,tolerance)
                    self.assertAlmostEqual(normalization,1.,places=12)
                self.assertTrue(np.any(abs(np.diff(configs["adaptive"][1],n=2))>1e-10))



    def test_exact_mueller_cache_preserves_convention_and_budget(self):
        from dustphysics.scattering import MiePreparation
        case,_,g=scattering_components(self.parcels,self.sample)[0]
        prep=MiePreparation(max_phase_bytes=1024**2)
        def evaluate(convention):
            return prep.phase_config(case,g,16,4096,.01,time_convention=convention,angular_grid="uniform")
        a=evaluate("+")
        original=dict(a)
        a["type"]="mutated"
        self.assertEqual(evaluate("+"),original)
        b=evaluate("-")
        self.assertNotEqual(original["m34"],b["m34"])
        self.assertEqual(prep.phase_hits,1)
        self.assertEqual(prep.phase_misses,2)
        self.assertLessEqual(prep.phase_bytes,prep.max_phase_bytes)
        disabled=MiePreparation(max_phase_bytes=0)
        self.assertEqual(disabled.phase_config(case,g,16,4096,.01,time_convention="+",angular_grid="uniform"),original)
        self.assertEqual(disabled.phase_bytes,0)


    def test_laboratory_linear_depolarization_definition(self):
        from benchmarks.measured_dust_polarization import linear_depolarization
        model=mueller_mixture(self.parcels,self.sample,[-1.,0.],time_convention="+")
        for i in range(2):
            self.assertAlmostEqual(linear_depolarization(model.phase_matrix_sr_inv[:,:,i]),0.)
        # An isotropic unpolarized output splits equally in the two analyzers.
        m=np.diag([1.,0.,0.,0.])
        self.assertEqual(linear_depolarization(m),1.)
        m[1,1]=.5
        self.assertAlmostEqual(linear_depolarization(m),1/3)
        m[0,1]=.1
        with self.assertRaises(ValueError):
            linear_depolarization(m)


    def test_spectral_cache_capacity_and_exact_reuse(self):
        from dustphysics.scattering import MiePreparation, SphereCase
        prep=MiePreparation.for_spectrum(24,35)
        self.assertEqual(prep.properties.cache_info().maxsize,840)
        cases=[SphereCase(d*1e-8, (400+10*w)*1e-9,1.5,.01)
               for d in range(1,25) for w in range(35)]
        expected=[prep.sphere(case) for case in cases]
        self.assertEqual([prep.sphere(case) for case in cases],expected)
        self.assertEqual(prep.properties.cache_info().misses,840)
        self.assertEqual(prep.properties.cache_info().hits,840)
        self.assertEqual(MiePreparation.for_spectrum(1000,100).properties.cache_info().maxsize,4096)
        self.assertEqual(MiePreparation.for_spectrum(0,35).properties.cache_info().maxsize,1)


    def test_independent_sphere_structural_fit_screen(self):
        import json
        from pathlib import Path
        from benchmarks.measured_dust_polarization import independent_sphere_residual_floor
        measurement = json.loads((Path(__file__).resolve().parents[1] /
            "reference/data/desert-dust-polarization-488.json").read_text())
        screen = independent_sphere_residual_floor(measurement)
        self.assertEqual(screen["status"], "tolerances_not_specified")
        rows = screen["residual_floors"]
        self.assertEqual(len(rows), 5)
        self.assertAlmostEqual(rows[0]["minimum_absolute_residual"], .6425)
        self.assertEqual([r["minimum_absolute_residual"] for r in rows[1:]], [.43,.41,.46,.41])
        excluded = independent_sphere_residual_floor(measurement,
            absolute_tolerances={"f22_over_f11": .1, "linear_depolarization": .1})
        self.assertEqual(excluded["status"], "structurally_infeasible")
        self.assertTrue(all(r["excludes_model_class"] for r in excluded["residual_floors"]))
        possible = independent_sphere_residual_floor(measurement,
            absolute_tolerances={"f22_over_f11": .7, "linear_depolarization": .5})
        self.assertEqual(possible["status"], "not_excluded_by_invariants")
        with self.assertRaises(ValueError):
            independent_sphere_residual_floor(measurement, absolute_tolerances={"f22_over_f11": .1})
        with self.assertRaises(ValueError):
            independent_sphere_residual_floor(measurement | {"f22_over_f11": float("nan")})

    def test_native_sphere_mixture_preserves_structural_invariant(self):
        from benchmarks.measured_dust_polarization import linear_depolarization
        model = mueller_mixture(self.parcels,self.sample,[-1.,-.95,0.,.75,1.],time_convention="+")
        m = model.phase_matrix_sr_inv
        np.testing.assert_allclose(m[1,1],m[0,0],rtol=1e-12,atol=0.)
        for i in range(m.shape[-1]):
            value = linear_depolarization(m[:,:,i])
            if value is not None:
                self.assertAlmostEqual(value,0.,places=12)


    def test_native_morphology_inventory_fails_closed(self):
        from benchmarks.measured_dust_polarization import native_morphology_admission
        common = dict.fromkeys(("orientation_matrix", "orientation_side",
            "orientation_efficiency", "lattice_matrix", "lattice_side",
            "lattice_efficiency", "mirror_symmetry", "reciprocity",
            "orientation_backscatter", "lattice_backscatter"), True)
        rows = []
        for name in ("sphere", "oblate", "prolate"):
            checks = dict(common)
            if name == "sphere":
                checks.update(dict.fromkeys(("mie_m11", "mie_m12", "mie_m34_opposite_sign"), False))
            elif name == "oblate":
                checks["orientation_backscatter"] = False
            else:
                checks["orientation_side"] = False
            rows.append({"geometry":name,"grid":48,"orientation_level":"fine",
                "pilot_admission_checks":checks,"minus_s21_over_s11":0.1,"s22_over_s11":0.8})
        report = {"attempts":rows,"pilot_admitted":False,"measurement":{
            "wavelength_nm":488,"backscatter_linear_depolarization":[{"wavelength_nm":488}]}}
        result = native_morphology_admission(report)
        self.assertEqual(result["status"],"numerical_admission_failed")
        self.assertFalse(result["scientific_fit_authorized"])
        self.assertEqual(result["rows"][1]["failed_checks"],["orientation_backscatter"])
        with self.assertRaises(ValueError):
            native_morphology_admission(report | {"pilot_admitted":True})
        with self.assertRaises(ValueError):
            native_morphology_admission(report | {"attempts":rows[:2]})
        for row in rows:
            row["pilot_admission_checks"] = dict.fromkeys(row["pilot_admission_checks"],True)
        passed = native_morphology_admission(report | {"pilot_admitted":True})
        self.assertEqual(passed["status"],"numerically_admitted_pilot")
        self.assertFalse(passed["scientific_fit_authorized"])
