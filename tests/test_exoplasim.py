import tempfile
import unittest
from pathlib import Path
from dustphysics.exoplasim import export_exoplasim


class ExoPlaSimTests(unittest.TestCase):
    def test_native_format_and_two_band_efficiencies(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            material = p / "material.yml"
            material.write_text("REFERENCES: synthetic test\nCOMMENTS: test only\nDATA:\n- type: tabulated nk\n  data: |\n    0.2 1.5 0.02\n    15 1.5 0.02\n")
            star = p / "star.dat"
            for f in (star, p / "star_hr.dat"):
                f.write_text("Wavelength Flux\n0.2 1\n0.3 1\n0.75 1\n1 1\n14 1\n15 1\n")
            result = export_exoplasim(material, star, 1e-7, 2500, p / "out")
            rows = (p / "out/dustphysics.dat").read_text().splitlines()
            self.assertEqual(len(rows), 9)
            self.assertEqual(len(result["constants"]), 8)
            for i in (0, 4):
                a, b, c, d = result["constants"][i:i+4]
                self.assertTrue(0 < b < a)
                self.assertTrue(0 <= c <= b)
                self.assertTrue(-1 <= d <= 1)

    def test_missing_base_spectrum_does_not_create_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            material = p / "material.yml"
            material.write_text("REFERENCES: synthetic test\nCOMMENTS: test only\nDATA:\n- type: tabulated nk\n  data: |\n    0.2 1.5 0.02\n    15 1.5 0.02\n")
            star = p / "star.dat"
            (p / "star_hr.dat").write_text("Wavelength Flux\n0.2 1\n0.3 1\n0.75 1\n1 1\n14 1\n15 1\n")
            output = p / "out"
            with self.assertRaisesRegex(ValueError, "Expected ordinary input file"):
                export_exoplasim(material, star, 1e-7, 2500, output)
            self.assertFalse(output.exists())
            star.write_bytes((p / "star_hr.dat").read_bytes())
            export_exoplasim(material, star, 1e-7, 2500, output)
            self.assertTrue((output / "manifest.json").is_file())
