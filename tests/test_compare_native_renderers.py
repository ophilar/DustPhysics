"""Deterministic checks of the statistical gate, not GPU runtime evidence."""
import unittest
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from benchmarks.compare_native_renderers import compare, paired_bound, MATCH_FIELDS
from dustphysics.imaging import CPU_VARIANT, CUDA_VARIANT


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
                          radiance_units="normalized",configuration={"imaging":{
                              "film_height":1,"film_width":1,"visible":{"seeds":[1,2,3,4]}}},
                          views=[{"cloud_cases":[{"array_prefix":"wave0_view0_load0_sun_scenario0"}]}])
            data={f"wave0_view0_load0_sun_seed{i}_raw":np.ones((1,1,4)) for i in (1,2,3,4)}
            for path,variant in zip(paths,(CPU_VARIANT,CUDA_VARIANT)):
                path.mkdir()
                (path/"report.json").write_text(json.dumps(report|{"native_variant":variant}))
                np.savez_compressed(path/"stokes.npz",**data)
            options=dict(absolute=.01,relative=.01,confidence=.95,max_archive_bytes=100000)
            self.assertTrue(compare(*paths,**options)["passed"])
            data.pop("wave0_view0_load0_sun_seed4_raw")
            np.savez_compressed(paths[1]/"stokes.npz",**data)
            with self.assertRaisesRegex(ValueError,"conditions and seeds"):
                compare(*paths,**options)
