import hashlib
import io
import unittest
from zipfile import ZipFile, BadZipFile

from scripts.source_acquisition import inspect_archive


def bundle(entries):
    out = io.BytesIO()
    with ZipFile(out, "w") as archive:
        for name, data in entries:
            archive.writestr(name, data)
    return out.getvalue()


class LwirDataTests(unittest.TestCase):
    def test_member_provenance(self):
        data = b"test bytes, not measured optical data"
        raw = bundle([("table.txt", data)])
        self.assertEqual(inspect_archive(raw, max_uncompressed_bytes=100),
                         [{"name": "table.txt", "bytes": len(data),
                           "sha256": hashlib.sha256(data).hexdigest()}])

    def test_reject_invalid_or_unsafe_archive(self):
        with self.assertRaises(BadZipFile):
            inspect_archive(b"not a ZIP", max_uncompressed_bytes=100)
        with self.assertRaisesRegex(ValueError, "Unsafe"):
            inspect_archive(bundle([("../data.txt", b"x")]), max_uncompressed_bytes=100)
        with self.assertRaisesRegex(ValueError, "budget"):
            inspect_archive(bundle([("data.txt", b"xy")]), max_uncompressed_bytes=1)
        with self.assertRaisesRegex(ValueError, "member budget"):
            inspect_archive(bundle([("a", b"x"), ("b", b"y")]), max_uncompressed_bytes=100, max_members=1)


class LongwaveTableTests(unittest.TestCase):
    def fixture(self):
        from dustphysics.longwave_data import GRID, HEADER
        return ("\t".join(HEADER)+"\n"+"\n".join(
            f"{w}\t0.95\t0.01\t0.03\t0.005" for w in GRID)).encode()

    def test_complete_spectrum_preserves_units_and_uncertainty(self):
        from dustphysics.longwave_data import parse_table
        rows = parse_table(self.fixture())
        self.assertEqual(len(rows), 601)
        self.assertEqual(rows[250].material.wavelength_m, 8e-6)
        self.assertEqual(rows[550].material.wavelength_m, 14e-6)
        self.assertEqual(rows[0].material.n, .95)
        self.assertEqual((rows[0].sigma_n, rows[0].sigma_k), (.03, .005))

    def test_schema_and_invalid_uncertainty_fail(self):
        from dustphysics.longwave_data import parse_table
        for raw in (self.fixture().replace(b"real_part", b"unknown", 1),
                    self.fixture().replace(b"3.02", b"3.03", 1),
                    self.fixture().replace(b"0.005", b"-0.005", 1),
                    self.fixture().rsplit(b"\n", 1)[0]):
            with self.assertRaises(ValueError):
                parse_table(raw)
