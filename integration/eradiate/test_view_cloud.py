import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from benchmarks.view_cloud import render_dashboard
from dustphysics.cloud_acquisition import cloud_maps


class CloudViewerTests(unittest.TestCase):
    def setUp(self):
        from os import environ
        from dustphysics.imaging import select_polarized_variant, CPU_VARIANT
        select_polarized_variant(environ.get("DUSTPHYSICS_TEST_VARIANT", CPU_VARIANT))

    def test_render_actual_cloud_maps(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            s=np.zeros((2,2,4))
            s[...,0]=1.
            s[...,1]=.3
            maps,metrics=cloud_maps(s,np.zeros_like(s),[0,45,90,135])
            case={"name":"external_scatter","array_prefix":"demo",**metrics}
            report={"complete":True,"objective":"cloud","profile":"test",
                    "mode":"visible","radiation_component":"external_scattering",
                    "native_variant":"scalar_mono_polarized","scope":"Illustrative",
                    "radiance_units":"normalized radiance",
                    "configuration":{"imaging":{"film_height":2,"film_width":2}},
                    "views":[{"view":{"name":"<view>"},"wavelength_m":520e-9,
                              "loading":{"requested_reference_tau":3},
                              "central_sightline_tau":2.,"illumination":{"name":"sun"},
                              "cloud_cases":[case]}]}
            (p/"report.json").write_text(json.dumps(report))
            np.savez_compressed(p/"stokes.npz",demo_observed=s,**{"demo_"+k:v for k,v in maps.items()})
            out=p/"viewer.html"
            self.assertEqual(render_dashboard(p,out,max_archive_bytes=100000),1)
            html=out.read_text()
            self.assertIn("data:image/png;base64,",html)
            self.assertIn("&lt;view&gt;",html)
            self.assertIn("Rejection (%)",html)
            self.assertIn("65",html)
            self.assertIn("external scattering rejection",html)
            report["radiation_component"]="total_thermal_observed"
            (p/"report.json").write_text(json.dumps(report))
            thermal=p/"thermal.html"
            self.assertEqual(render_dashboard(p,thermal,max_archive_bytes=100000),1)
            self.assertIn("total observed attenuation, not external scattering rejection",thermal.read_text())
            report["complete"]=False
            (p/"report.json").write_text(json.dumps(report))
            with self.assertRaises(ValueError):
                render_dashboard(p,p/"invalid.html",max_archive_bytes=100000)
