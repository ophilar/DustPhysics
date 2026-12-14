import unittest
from benchmarks.thermal_particle_case import (gas_reference, reference,
    check_temperature, GAS_K, PARTICLE_K, TIMES)


class ThermalParticleCaseTests(unittest.TestCase):
    def test_fixture_admits_small_kn_and_biot(self):
        gas,k=gas_reference()
        self.assertGreater(k,.02)
        self.assertLess(k,.04)
        previous=PARTICLE_K
        for time in TIMES:
            expected=reference(time)
            self.assertLess(expected["biot"],.1)
            self.assertLess(expected["knudsen_diameter"],.01)
            self.assertEqual(check_temperature(expected["temperature_k"],time,previous),
                             expected["temperature_k"])
            previous=expected["temperature_k"]
        self.assertGreater(previous,GAS_K)
        self.assertLess(previous,PARTICLE_K)
        with self.assertRaises(ValueError):
            check_temperature(PARTICLE_K,TIMES[-1],PARTICLE_K)
