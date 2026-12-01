import unittest
from unittest.mock import patch
from math import ulp
from dustphysics.scattering import SphereCase,mie_properties
from benchmarks.dda_cluster import cross_section_grid_errors

class NearLosslessTests(unittest.TestCase):
    def test_mie_bounded_roundoff(self):
        case=SphereCase(1e-7,1.064e-6,1.45,1e-72)
        with patch("miepython.efficiencies_mx",return_value=(1.-ulp(1.),1.,0.,0.)):
            eff,_=mie_properties(case)
            self.assertEqual(eff.absorption,0)
            self.assertEqual(eff.extinction,eff.scattering)
        with patch("miepython.efficiencies_mx",return_value=(.9,1.,0.,0.)):
            with self.assertRaises(ArithmeticError):
                mie_properties(case)
    def test_zero_absorption_grid_comparison(self):
        e=cross_section_grid_errors((1e-14,0,1e-14),(1e-14,-1e-23,1e-14),
                                   absorption_floor_fraction=2e-7)
        self.assertLess(e[1],.05)
        e=cross_section_grid_errors((1e-14,0,1e-14),(1e-14,1e-20,1e-14),
                                   absorption_floor_fraction=2e-7)
        self.assertGreater(e[1],.05)
    def test_relative_scattering_gate_is_preserved(self):
        e=cross_section_grid_errors((1e-14,1e-14,1e-20),(1e-14,1e-14,9e-21),
                                   absorption_floor_fraction=2e-7)
        self.assertAlmostEqual(e[2],.1)
