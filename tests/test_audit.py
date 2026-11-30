import contextlib
import io
import unittest
from audit import audit, EXPECTED

class AuditTests(unittest.TestCase):
    def setUp(self):
        self.good = "\n".join(f"'{name}' depends on axioms: [propext, Classical.choice, Quot.sound]" for name in sorted(EXPECTED))

    def test_standard_axioms(self):
        with contextlib.redirect_stdout(io.StringIO()):
            audit(self.good)

    def test_axiom_free(self):
        with contextlib.redirect_stdout(io.StringIO()):
            audit("\n".join(f"'{name}' does not depend on any axioms" for name in EXPECTED))

    def test_missing(self):
        with self.assertRaises(ValueError):
            audit("\n".join(self.good.splitlines()[1:]))

    def test_duplicate(self):
        with self.assertRaises(ValueError):
            audit(self.good + "\n" + self.good.splitlines()[0])

    def test_disallowed(self):
        with self.assertRaises(ValueError):
            audit(self.good.replace("propext", "sorryAx", 1))

if __name__ == "__main__":
    unittest.main()
