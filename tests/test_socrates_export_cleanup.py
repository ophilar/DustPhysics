import json
from pathlib import Path
import sys
import tempfile
import unittest
from dustphysics.socrates import average


class ExportCleanupTests(unittest.TestCase):
    def test_failure_does_not_publish_partial_bundle(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            optics = root / "optics.json"
            optics.write_text(json.dumps({
                "schema": "dustphysics.aerosol-optics.v1",
                "closure": "independent-homogeneous-spheres-unit-index-host",
                "material": {"density_kg_m3": 2500.},
                "mean_particle_volume_m3": 1e-18,
                "effective_radius_m": 1e-6,
                "spectral": [{"wavelength_m": w, "absorption_m2_kg": 1.,
                              "scattering_m2_kg": 2., "asymmetry": .5}
                             for w in (1e-7, 2e-7)],
            }))
            spectrum = root / "spectrum.sf"
            spectrum.write_text("*BLOCK: TYPE = 1: SUBTYPE = 0: VERSION = 0\n1 1e-7 2e-7\n*END\n")
            output = root / "out"
            with self.assertRaises(FileNotFoundError):
                average(optics, spectrum, sys.executable, output, weighting="solar",
                        solar_spectrum=root / "missing.dat", timeout_seconds=10)
            self.assertFalse(output.exists())
            with self.assertRaisesRegex(RuntimeError, "SOCRATES failed"):
                average(optics, spectrum, sys.executable, output, weighting="uniform",
                        timeout_seconds=10)
            self.assertFalse(output.exists())
            output.mkdir()
            marker = output / "existing.txt"
            marker.write_text("preserve")
            with self.assertRaises(FileExistsError):
                average(optics, spectrum, sys.executable, output, weighting="uniform",
                        timeout_seconds=10)
            self.assertEqual(marker.read_text(), "preserve")
