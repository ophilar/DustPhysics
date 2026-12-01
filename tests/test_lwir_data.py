import hashlib
import io
import unittest
from zipfile import ZipFile, BadZipFile

from scripts.fetch_lwir_data import inspect_archive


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
