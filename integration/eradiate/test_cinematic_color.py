"""Native observer and actual EXR/PNG conversion with synthetic radiance."""
import json
import tempfile
import unittest
from pathlib import Path
from importlib.metadata import version
import numpy as np
from dustphysics.cinematic_color import observer_weights,render_color
from dustphysics.imaging import select_polarized_variant,CPU_VARIANT
from dustphysics.socrates import fingerprint


class CinematicColorTests(unittest.TestCase):
    def test_native_color_conversion(self):
        select_polarized_variant(CPU_VARIANT)
        waves=np.arange(360.,831.,5.)*1e-9
        weights=observer_weights(waves)
        # Equal energy spectrum: native integral of ybar is about 106.75 nm.
        self.assertAlmostEqual(weights[:,1].sum(),683*106.7502594e-9,delta=2e-8)
        with self.assertRaises(ValueError):
            observer_weights(waves[::2])
        with self.assertRaises(ValueError):
            observer_weights(waves[1:])
        with self.assertRaises(ValueError):
            observer_weights(waves,max_gap_nm=4.)
        import mitsuba as mi
        d65=np.asarray([float(mi.cie_d65(float(w*1e9))) for w in waves])
        xyz=d65@weights
        rgb=np.asarray(mi.xyz_to_srgb(mi.Color3f(*xyz)),dtype=float).reshape(3)
        np.testing.assert_allclose(rgb/rgb[1],np.ones(3),rtol=.01)
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            frame=np.zeros((2,2,4))
            frame[...,0]=1e6
            np.savez(root/"stokes.npz",**{f"wavelength_{i:04d}":frame for i in range(len(waves))})
            (root/"report.json").write_text(json.dumps({
                "schema":"dustphysics.spherical-render.v1","complete":True,
                "radiance_units":"W m^-2 sr^-1 m^-1","kernel":version("eradiate-mitsuba"),
                "stokes_sha256":fingerprint(root/"stokes.npz"),"wavelengths_m":waves.tolist()}))
            out=root/"color"
            render_color(root,out,exposure=.01,max_frame_bytes=4096)
            xyz=np.load(out/"xyz.npy",allow_pickle=False)
            self.assertAlmostEqual(float(xyz[0,0,1]),683*106.7502594e-3,delta=.02)
            self.assertTrue((out/"linear_rgb.exr").is_file())
            self.assertTrue((out/"preview.png").read_bytes().startswith(b"\x89PNG"))
