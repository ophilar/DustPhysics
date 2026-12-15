"""Deterministic checks of the statistical gate, not GPU runtime evidence."""
import unittest
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from benchmarks.compare_native_renderers import compare, paired_bound, MATCH_FIELDS
from dustphysics.imaging import CPU_VARIANT, CUDA_VARIANT
from copy import deepcopy


class NativeRendererComparisonTests(unittest.TestCase):
    def test_equivalence_requires_upper_bound_inside_margin(self):
        a=np.zeros((4,1,1,4))
        a[...,0]=1
        self.assertTrue(paired_bound(a,a,absolute=.01,relative=0,critical=3)["passed"])
        b=a.copy()
        b[...,2]=.02
        self.assertFalse(paired_bound(a,b,absolute=.01,relative=0,critical=3)["passed"])
        b=a.copy()
        b[:,0,0,2]=[-.03,.03,-.03,.03]
        self.assertFalse(paired_bound(a,b,absolute=.01,relative=0,critical=3)["passed"])

    def test_complete_archive_pair_and_missing_seed(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            paths=[root/"cpu",root/"cuda"]
            report={key:None for key in MATCH_FIELDS}
            report.update(complete=True,objective="cloud",mode="visible",profile="fixture",
                          wavelength_nm=520,radiance_units="normalized",
                          reference_loading_rays=[{"name":"view","spectrum":[{"wavelength_m":5.2e-7,"optical_depth":1.}]}],
                          configuration={"grid":{"origin_m":[0,0,0],"spacing_m":[1,1,1],"shape":[1,1,1]},
                              "views":[{"name":"view"}],"imaging":{
                              "film_height":1,"film_width":1,"phase":{"max_weight_bytes":4},
                              "loading_reference_view":"view","loading_reference_wavelength_m":5.2e-7,
                              "reference_optical_depths":[3.],
                              "profiles":{"fixture":{"objective":"cloud","loading_selection":[None],
                                  "modes":["visible"],"grid_refinement":1,"film_refinement":1}},
                              "visible":{"seeds":[1,2,3,4],"wavelengths_nm":[520],"illuminations":[{"name":"sun"}]}}},
                          views=[{"cloud_cases":[{"array_prefix":"wave0_view0_load0_sun_scenario0"}]}])
            report["native_wheel"]={"wheel_sha256":"a"*64,"package_tree_sha256":"b"*64}
            plan=deepcopy(report["configuration"])
            data={f"wave0_view0_load0_sun_seed{i}_raw":np.ones((1,1,4)) for i in (1,2,3,4)}
            for path,variant in zip(paths,(CPU_VARIANT,CUDA_VARIANT)):
                path.mkdir()
                (path/"report.json").write_text(json.dumps(report|{"native_variant":variant}))
                np.savez_compressed(path/"stokes.npz",**data)
            options=dict(planned_config=plan,mode="visible",profile="fixture",wavelength_nm=520,
                         absolute=.01,relative=.01,confidence=.95,max_archive_bytes=100000)
            self.assertTrue(compare(*paths,**options)["passed"])
            # Isolate storage on the same CPU or CUDA variant, without
            # changing configuration, acquisition inventory, or raw arrays.
            for variant in (CPU_VARIANT,CUDA_VARIANT):
                for path,storage in zip(paths,("dense","exact_level_zero_sparse")):
                    (path/"report.json").write_text(json.dumps(report|{
                        "native_variant":variant,"optical_storage":storage}))
                result=compare(*paths,**options,axis="storage")
                self.assertTrue(result["passed"])
                self.assertEqual(result["native_variant"],variant)
                self.assertEqual(result["comparison_axis"],"storage")
                self.assertIn("dense",result)
                self.assertIn("sparse",result)
                self.assertIn("mean_dense_I",next(iter(result["acquisitions"].values())))
                with self.assertRaisesRegex(ValueError,"explicit CPU"):
                    compare(*paths,**options)
            # Mixed device/storage comparisons must be rejected.
            (paths[0]/"report.json").write_text(json.dumps(report|{
                "native_variant":CPU_VARIANT,"optical_storage":"dense"}))
            with self.assertRaisesRegex(ValueError,"same native variant"):
                compare(*paths,**options,axis="storage")
            with self.assertRaisesRegex(ValueError,"matched optical storage"):
                compare(*paths,**options)
            for path,variant in zip(paths,(CPU_VARIANT,CUDA_VARIANT)):
                (path/"report.json").write_text(json.dumps(report|{"native_variant":variant}))
            data.pop("wave0_view0_load0_sun_seed4_raw")
            np.savez_compressed(paths[1]/"stokes.npz",**data)
            with self.assertRaisesRegex(ValueError,"conditions and seeds"):
                compare(*paths,**options)

            # Omitting a planned view from both reports cannot make them pass.
            report["configuration"]["views"].append({"name":"second"})
            for path,variant in zip(paths,(CPU_VARIANT,CUDA_VARIANT)):
                (path/"report.json").write_text(json.dumps(report|{"native_variant":variant}))
            with self.assertRaisesRegex(ValueError,"independently supplied acquisition plan"):
                compare(*paths,**options)
            with self.assertRaisesRegex(ValueError,"planned condition inventory"):
                compare(*paths,**(options|{"planned_config":report["configuration"]}))



    def test_online_statistics_match_batch_formula(self):
        from benchmarks.compare_native_renderers import paired_bound_stream
        rng=np.random.default_rng(42)
        a=rng.normal(size=(9,3,2,4))
        b=a+rng.normal(scale=.01,size=a.shape)
        d=b-a
        se=d.std(axis=0,ddof=1)/np.sqrt(len(a))
        scale=np.maximum(np.abs(a[...,0].mean(axis=0)),np.abs(b[...,0].mean(axis=0)))
        expected=(np.abs(d.mean(axis=0))+3*se)/(.01+.1*scale[...,None])
        result=paired_bound_stream(zip(a,b,strict=True),absolute=.01,relative=.1,critical=3)
        self.assertAlmostEqual(result["maximum_upper_bound_to_margin"],float(expected.max()),places=12)
        self.assertAlmostEqual(result["maximum_paired_standard_error"],float(se.max()),places=12)

    def test_reconstruction_and_majorant_comparison_axes(self):
        from benchmarks.compare_native_renderers import comparison_identity,condition_identity
        exact={"native_variant":CPU_VARIANT,"optical_storage":"exact_level_zero_sparse"}
        adaptive={**exact,"optical_storage":"adaptive_hierarchy_sparse",
                  "reconstruction":{"field_sha256":"a"*64}}
        self.assertEqual(comparison_identity(exact,adaptive,"reconstruction"),("exact","adaptive"))
        self.assertEqual(comparison_identity(adaptive,{**adaptive,"native_variant":CUDA_VARIANT},"device"),("cpu","cuda"))
        local={**adaptive,"sparse_majorant":{"resolution":[4,4,4],"max_bytes":256,"max_overlaps":1000}}
        self.assertEqual(comparison_identity(adaptive,local,"majorant"),("global_majorant","local_majorant"))
        with self.assertRaisesRegex(ValueError,"pinned hierarchy"):
            comparison_identity(exact,{**adaptive,"reconstruction":{}},"reconstruction")
        with self.assertRaisesRegex(ValueError,"global tracking"):
            comparison_identity(exact,local,"reconstruction")
        with self.assertRaisesRegex(ValueError,"matched sparse storage and hierarchy"):
            comparison_identity(exact,local,"majorant")
        with self.assertRaisesRegex(ValueError,"matched optical storage"):
            comparison_identity(adaptive,{**local,"native_variant":CUDA_VARIANT},"device")
        report={key:None for key in MATCH_FIELDS}
        report["loading_cases"]=[{"factor":1.,"max_cell_solid_fraction":.1}]
        other={**report,"loading_cases":[{"factor":1.,"max_cell_solid_fraction":.2}]}
        self.assertEqual(condition_identity(report,"reconstruction"),condition_identity(other,"reconstruction"))
        self.assertNotEqual(condition_identity(report),condition_identity(other))
