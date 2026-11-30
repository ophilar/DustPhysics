import tempfile
import unittest
from pathlib import Path
from dustphysics.scattering import SphereCase, Efficiencies, mie_sphere, discrepancy, read_adda_efficiencies

class ScatteringTests(unittest.TestCase):
    def test_index_matched_sphere(self):
        result = mie_sphere(SphereCase(1e-6, 550e-9, 1, 0))
        self.assertAlmostEqual(result.extinction, 0, places=10)
        self.assertAlmostEqual(result.scattering, 0, places=10)

    def test_lossless_and_absorbing_spheres(self):
        clear = mie_sphere(SphereCase(1e-6, 550e-9, 1.5, 0))
        absorbing = mie_sphere(SphereCase(1e-6, 550e-9, 1.5, 0.01))
        self.assertAlmostEqual(clear.absorption, 0, places=10)
        self.assertGreater(absorbing.absorption, 0)
        self.assertGreater(absorbing.scattering, 0)

    def test_reference_zero_is_not_divided_by(self):
        errors, passed = discrepancy(Efficiencies(1,0.001,0.999), Efficiencies(1,0,1), 0.0001, 0.01)
        self.assertFalse(passed)
        self.assertEqual(errors["absorption"], 0.001)

    def test_parse_documented_cross_section_format(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"CrossSec-Y"
            path.write_text("Cext = 135.0449046\nQext = 3.79114961\nCabs = 0\nQabs = 0\n")
            self.assertEqual(read_adda_efficiencies(path), Efficiencies(3.79114961,0,3.79114961))
