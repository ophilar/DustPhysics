"""Native color-space conversion and HDR/display output admission."""
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from dustphysics.imaging import select_polarized_variant, CPU_VARIANT
from dustphysics.photometric import color_weights, render_display
from dustphysics.socrates import fingerprint
from dustphysics.stokes_archive import StokesArchive


class PhotometricTests(unittest.TestCase):
    def setUp(self):
        select_polarized_variant(CPU_VARIANT)

    def test_native_color_quadrature(self):
        import mitsuba as mi
        wavelengths=np.arange(360.,831.,5.)*1e-9
        xyz,rgb=color_weights(wavelengths,max_gap_nm=5.)
        self.assertAlmostEqual(float(xyz[:,1].sum()),
            683e-9/float(mi.MI_CIE_Y_NORMALIZATION),delta=1e-9)
        d65=np.array([float(mi.cie_d65(float(w*1e9))) for w in wavelengths])
        color=d65@rgb
        np.testing.assert_allclose(color/color[1],np.ones(3),rtol=.01)
        with self.assertRaises(ValueError):
            color_weights(wavelengths[1:],max_gap_nm=5.)
        with self.assertRaises(ValueError):
            color_weights(wavelengths,max_gap_nm=4.)

    def test_native_hdr_and_png(self):
        wavelengths=np.arange(360.,831.,5.)*1e-9
        with tempfile.TemporaryDirectory() as tmp:
            run=Path(tmp)/"run"
            run.mkdir()
            archive=StokesArchive(run)
            for i,w in enumerate(wavelengths):
                image=np.zeros((2,3,4))
                image[...,0]=1e6
                archive[f"wavelength_{i:04d}"]=image
            archive.finish()
            (run/"report.json").write_text(json.dumps({
                "schema":"dustphysics.spherical-render.v1","complete":True,
                "radiance_units":"W m^-2 sr^-1 m^-1","wavelengths_m":wavelengths.tolist(),
                "stokes_sha256":fingerprint(run/"stokes.npz")}))
            out=Path(tmp)/"display"
            r=render_display(run,out,white_luminance_cd_m2=100.,max_gap_nm=5.)
            self.assertGreater(r["max_Y_cd_m2"],0)
            self.assertEqual(np.load(out/"xyz_cd_m2.npy",allow_pickle=False).shape,(2,3,3))
            self.assertTrue((out/"linear.exr").stat().st_size>0)
            self.assertEqual((out/"preview.png").read_bytes()[:8],bytes.fromhex("89504e470d0a1a0a"))
