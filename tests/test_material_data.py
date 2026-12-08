import unittest,tempfile
from pathlib import Path
from dustphysics.material_data import TabulatedMaterial

class MaterialDataTests(unittest.TestCase):
    def test_tabulated_interpolation_and_bounds(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"nk.yml"
            path.write_text("REFERENCES: test source\nCOMMENTS: test material\nDATA:\n  - type: tabulated nk\n    data: |\n      0.4 1.4 0.02\n      0.6 1.6 0.04\n")
            table=TabulatedMaterial.from_yaml(path)
            sample=table.sample(0.5e-6)
            self.assertAlmostEqual(sample.n,1.5)
            self.assertAlmostEqual(sample.k,.03)
            self.assertAlmostEqual(table.sample(table.rows[0][0]).n,1.4)
            with self.assertRaisesRegex(ValueError,"extrapolation"):
                table.sample(.7e-6)
            self.assertEqual(len(table.source_sha256),64)
    def test_reject_incomplete_and_nonpassive_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"nk.yml"
            for content in ("  - type: tabulated n\n    data: |\n      0.4 1.5\n",
                "  - type: tabulated nk\n    data: |\n      0.4 1.5 -0.01\n      0.6 1.5 0.01\n"):
                path.write_text("REFERENCES: test\nCOMMENTS: test\nDATA:\n"+content)
                with self.assertRaises(ValueError):
                    TabulatedMaterial.from_yaml(path)


    def test_material_input_byte_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"nk.yml"
            path.write_text("X"*64)
            with self.assertRaisesRegex(ValueError,"budget"):
                TabulatedMaterial.from_yaml(path,max_bytes=32)
