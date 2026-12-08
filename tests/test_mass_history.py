import unittest
from dustphysics.mass_history import MassState, audit_mass_history


class MassHistoryTests(unittest.TestCase):
    def setUp(self):
        self.states = [
            MassState(0,0,0,0,0,0),
            MassState(1,0.0008,0.001,0.0001,0.00007,0.00003),
            MassState(2,0.0005,0.001,0.0003,0.0001,0.0001),
            MassState(3,0,0.001,0.0006,0.0002,0.0002),
        ]

    def audit(self, states):
        return audit_mass_history(states, absolute_kg=1e-12, relative=1e-9)

    def test_injection_evolution_and_clearance(self):
        report = self.audit(self.states)
        self.assertTrue(report["passed"])
        self.assertLess(report["max_global_residual_kg"],1e-18)

    def test_transient_error_not_hidden_by_final_balance(self):
        states=self.states.copy()
        states[1]=MassState(1,0.0007,0.001,0.0001,0.00007,0.00003)
        report=self.audit(states)
        self.assertFalse(report["passed"])
        self.assertFalse(report["rows"][0]["interval"]["passed"])
        self.assertTrue(report["rows"][-1]["global"]["passed"])

    def test_counter_reset_and_time_order_rejected(self):
        with self.assertRaisesRegex(ValueError,"decreased"):
            self.audit([self.states[1],MassState(2,0.0005,0.0009,0.0003,0.0001,0.0001)])
        with self.assertRaisesRegex(ValueError,"increasing"):
            self.audit([self.states[1],self.states[1]])

    def test_restart_uses_actual_baseline(self):
        self.assertTrue(self.audit(self.states[1:])["passed"])

    def test_no_inventory_and_spurious_mass(self):
        result=self.audit([MassState(0,0,0,0,0,0),MassState(1,1e-9,0,0,0,0)])
        self.assertFalse(result["passed"])

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            MassState(0,float("nan"),0,0,0,0)
        with self.assertRaises(ValueError):
            self.audit(self.states[:1])
        with self.assertRaises(ValueError):
            audit_mass_history(self.states,absolute_kg=0,relative=0)


class ExactCounterAuditTests(unittest.TestCase):
    def test_small_counter_residual_is_not_rounded_away(self):
        from dustphysics.mass_history import MassState,audit_mass_history
        start=MassState(0,0,1,0,0,0)
        end=MassState(1,0,1e16,1e16,0,0)
        result=audit_mass_history([start,end],absolute_kg=.5,relative=0.)
        self.assertFalse(result["passed"])
        self.assertEqual(result["rows"][0]["global"]["residual_kg"],1.)
