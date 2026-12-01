import unittest
from benchmarks.foam_mass_history import parse_history
from dustphysics.mass_history import audit_mass_history


def report(time,mass,added,outlet):
    lines=[f"Time = {time}s",f"    Current mass in system = {mass}",
           f"        mass introduced = {added/2}",
           f"        mass introduced = {added/2}"]
    for patch in ("walls","lowerInlet","upperInlet","outlet"):
        lines += [f"    Parcel fate (number, mass) : patch {patch}",
                  f"      - escape = 0, {outlet if patch=='outlet' else 0}",
                  "      - stick = 0, 0"]
    return "\n".join(lines)


class FoamMassHistoryTests(unittest.TestCase):
    def setUp(self):
        self.text=report(.1,.01,.01,0)+"\n"+report(.2,.005,.02,.015)

    def test_native_fields_and_balance(self):
        states=parse_history(self.text)
        self.assertEqual(len(states),3)
        self.assertEqual(states[-1].exhausted_kg,.015)
        self.assertTrue(audit_mass_history(states,absolute_kg=1e-12,relative=1e-9)["passed"])

    def test_incomplete_duplicate_and_unsupported_loss(self):
        for text in (self.text.replace("      - stick = 0, 0","",1),
                     self.text.replace("      - stick = 0, 0","      - stick = 0, 1e-6",1),
                     self.text.replace("patch walls","patch outlet",1)):
            with self.assertRaises(ValueError):
                parse_history(text)

    def test_counter_reset(self):
        with self.assertRaisesRegex(ValueError,"decreased"):
            parse_history(report(.1,.01,.01,0)+"\n"+report(.2,.005,.005,0))

    def test_explicit_pulse_inlet_escape(self):
        text=self.text.replace("patch lowerInlet\n      - escape = 0, 0",
                               "patch lowerInlet\n      - escape = 0, 0.001")
        with self.assertRaisesRegex(ValueError,"non-outlet"):
            parse_history(text)
        states=parse_history(text,allow_inlet_escape=True)
        self.assertAlmostEqual(states[-1].exhausted_kg,.016)
