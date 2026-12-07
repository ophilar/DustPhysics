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

            # The native output, not a fixture, crosses the project boundary.
            # Only the consumer's stdlib interface is loaded; no environment merger.
            if os.environ.get("IRRIMPHYSICS_SOURCE"):
                import json
                import sys
                sys.path.insert(0, os.environ["IRRIMPHYSICS_SOURCE"])
                try:
                    from irrimphysics.engines.aerosol import evaluate_column
                    column = path / "column.json"
                    column.write_text(json.dumps([
                        {"air_column_kg_m2": 100., "aerosol_mass_mixing_ratio_kg_kg": .001},
                        {"air_column_kg_m2": 100., "aerosol_mass_mixing_ratio_kg_kg": 0.}]))
                    report = evaluate_column(path / "native/bands.json", spectrum, column, path / "column-result.json")
                    for native, planetary, clear in zip(result["bands"], report["layers"][0]["bands"],
                                                        report["layers"][1]["bands"], strict=True):
                        self.assertAlmostEqual(planetary["tau_absorption"], .1*native["absorption_m2_kg"])
                        self.assertAlmostEqual(planetary["tau_scattering"], .1*native["scattering_m2_kg"])
                        self.assertEqual(clear["tau_extinction"], 0.)
                finally:
                    sys.path.remove(os.environ["IRRIMPHYSICS_SOURCE"])
