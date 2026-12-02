import unittest
from benchmarks.foam_mass_history import parse_history, main
from dustphysics.mass_history import audit_mass_history


def report(time,mass,added,outlet):
    lines=[f"Time = {time}s","    Current number of parcels = 10",f"    Current mass in system = {mass}",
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


    def test_vehicle_retained_deposition_not_double_counted(self):
        def vehicle(t,total,added,stick,escape):
            lines=[f"Time = {t}s",f"Current mass in system = {total}",
                   f"mass introduced = {added/2}",f"mass introduced = {added/2}"]
            for patch in ("ground","wall","inlet","freestream"):
                lines.extend([f"Parcel fate (number, mass) : patch {patch}",
                              f"- escape = 0, {escape if patch=='freestream' else 0}",
                              f"- stick = 0, {stick if patch=='ground' else 0}"])
            return "\n".join(lines)
        raw=vehicle(.1,.009,.01,.002,.001)+"\n"+vehicle(.2,.015,.02,.004,.005)
        states=parse_history(raw,vehicle_source_count=2)
        self.assertAlmostEqual(states[-1].suspended_kg,.011)
        self.assertAlmostEqual(states[-1].deposited_kg,.004)
        self.assertAlmostEqual(states[-1].exhausted_kg,.005)
        self.assertTrue(audit_mass_history(states,absolute_kg=1e-12,relative=1e-9)["passed"])
        for bad in (raw.replace("patch wall","patch unknown"),raw.replace("- stick = 0, 0.004","- stick = 0, 0.016"),raw.replace("patch ground","patch freestream")):
            with self.assertRaises(ValueError):
                parse_history(bad,vehicle_source_count=2)


    def test_legacy_and_vehicle_cli(self):
        import contextlib
        import io
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            root=Path(tmp)
            log=root/"native.log"
            log.write_text(self.text)
            args=["--source",str(log),"--absolute-kg","1e-12","--relative","1e-9"]
            out=root/"legacy.json"
            with self.assertRaises(SystemExit) as result:
                main(args+["--output",str(out)])
            self.assertEqual(result.exception.code,0)
            self.assertTrue(json.loads(out.read_text())["passed"])
            log.write_text(self.text.replace("patch walls","patch ground").replace("patch lowerInlet","patch inlet").replace("patch upperInlet","patch wall").replace("patch outlet","patch freestream"))
            source=root/"source.json"
            source.write_text(json.dumps({"sources":[{},{}]}))
            out=root/"vehicle.json"
            with self.assertRaises(SystemExit) as result:
                main(args+["--output",str(out),"--vehicle-source",str(source)])
            self.assertEqual(result.exception.code,0)
            self.assertEqual(json.loads(out.read_text())["scope"],"vehicle retained-stick inventory, rounded native log counters")
            self.assertEqual(json.loads(out.read_text())["parcel_counts"][-1],
                             {"time_s":.2,"total":10,"airborne":10,"deposited":0})
