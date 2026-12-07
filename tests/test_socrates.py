import os
from pathlib import Path
import tempfile
import unittest
from dustphysics.aerosol import export_optics
from dustphysics.coupling import MaterialSample
from dustphysics.socrates import average, read_averages, spectral_bands


class SocratesTests(unittest.TestCase):
    def test_band_protocol(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "test"
            path.write_text("*BLOCK: TYPE = 1: SUBTYPE = 0: VERSION = 0\n1 1e-7 2e-7\n*END\n")
            bands = spectral_bands(path)
            self.assertEqual(bands, [(1e-7, 2e-7)])
            path.write_text("Band Absorption Scattering Phase\n1 2e-6 3e-6 0.6\n")
            self.assertEqual(read_averages(path, bands, 1e-6)[0]["scattering_m2_kg"], 3.0)
            with self.assertRaises(ValueError):
                read_averages(path, bands * 2, 1e-6)

    @unittest.skipUnless(os.environ.get("SOCRATES_ROOT"), "Requires selected native SOCRATES build")
    def test_native_socrates(self):
        root = Path(os.environ["SOCRATES_ROOT"])
        spectrum = root / "data/spectra/dev/sp_sw_6_jm2"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            optical = path / "optics.json"
            # Explicit synthetic validation material; no planetary calibration claim.
            import numpy as np
            samples = tuple(MaterialSample(float(w), 1.5, 0.01)
                            for w in np.geomspace(1e-7, 2e-5, 121))
            export_optics(optical, counts={1e-6: 1}, density_kg_m3=2500, spectrum=samples,
                          material_sha256="a"*64, material_reference="synthetic native protocol test")
            result = average(optical, spectrum, root / "bin/scatter_average_90", path / "native",
                             weighting="uniform", timeout_seconds=120)
            self.assertEqual(len(result["bands"]), 6)
            self.assertTrue(all(row["absorption_m2_kg"] > 0 and row["scattering_m2_kg"] > 0 for row in result["bands"]))
