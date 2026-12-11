import tempfile
import unittest
from pathlib import Path

from scripts.check_dependency_locks import pins


class DependencyLockTests(unittest.TestCase):
    def test_multiple_wheel_hashes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "lock.txt"
            path.write_text("example==1.2.3 --hash=sha256:" + "a" * 64
                            + " --hash=sha256:" + "b" * 64 + "\n")
            self.assertEqual(pins(path, locked=True), {"example": "1.2.3"})
            with self.assertRaises(ValueError):
                pins(path, locked=False)

    def test_reject_missing_or_malformed_hash(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "lock.txt"
            for suffix in ("", " --hash=sha256:" + "a" * 63,
                           " --hash=sha256:" + "a" * 64 + " --hash=sha256:bad"):
                with self.subTest(suffix=suffix):
                    path.write_text("example==1.2.3" + suffix + "\n")
                    with self.assertRaises(ValueError):
                        pins(path, locked=True)
