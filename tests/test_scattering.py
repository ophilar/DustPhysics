import tempfile
import unittest
from pathlib import Path
from dustphysics.scattering import SphereCase, Efficiencies, mie_sphere, discrepancy, read_adda_efficiencies, read_adda_cross_sections, run_adda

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

    def test_nonpassive_adda_output_cannot_enter_comparison(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"CrossSec-Y"
            for ext, absorption in ((1.0, 1.1), (1.0, -0.1), (-0.1, 0.0)):
                with self.subTest(ext=ext, absorption=absorption):
                    path.write_text(f"Qext = {ext}\nQabs = {absorption}\n")
                    with self.assertRaises(ValueError):
                        read_adda_efficiencies(path)

    def test_adda_passivity_allows_only_roundoff_at_boundaries(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"CrossSec-Y"
            path.write_text("Qext = 1\nQabs = 1.0000000000000002\n")
            self.assertEqual(read_adda_efficiencies(path), Efficiencies(1, 1, 0))
            path.write_text("Qext = 1\nQabs = -2.220446049250313e-16\n")
            self.assertEqual(read_adda_efficiencies(path), Efficiencies(1, 0, 1))

    def test_discrepancy_cannot_receive_negative_solver_efficiency(self):
        with self.assertRaisesRegex(ValueError, "Negative passive solver efficiency"):
            discrepancy(Efficiencies(1, 1.1, -0.1), Efficiencies(1, .9, .1), .21, 0)

    def test_cross_sections_reject_nonpassive_output(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"CrossSec-Y"
            for ext, absorption, scattering in ((1, 2, 0), (1, 0, -1), (-1, 0, 0)):
                path.write_text(f"Cext = {ext}\nCabs = {absorption}\nCsca = {scattering}\n")
                with self.assertRaises(ValueError):
                    read_adda_cross_sections(path)

    def test_cross_sections_preserve_explicit_roundoff_evidence(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"CrossSec-Y"
            path.write_text("Cext = 1\nCabs = -1e-9\nCsca = 1\n")
            with self.assertRaises(ValueError):
                read_adda_cross_sections(path)
            self.assertAlmostEqual(read_adda_cross_sections(path, absorption_roundoff_fraction=1e-8)[1], -1e-21)

    def test_invalid_timeout_rejected_before_native_execution(self):
        case=SphereCase(1e-6,550e-9,1.5,0.01)
        for timeout in (0,-1,float("inf"),float("nan"),True):
            with self.subTest(timeout=timeout),self.assertRaisesRegex(ValueError,"timeout"):
                run_adda(case,16,8,"unused","unused",timeout,shape=("sphere",))
