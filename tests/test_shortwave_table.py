"""Fail closed on changed source bytes and unsafe workbook XML."""
import hashlib
from io import BytesIO
import unittest
from zipfile import ZipFile
from defusedxml.common import DTDForbidden
from scripts.fetch_shortwave_table import reconcile


class ShortwaveTableTests(unittest.TestCase):
    def test_changed_workbook_rejected_before_parsing(self):
        with self.assertRaisesRegex(ValueError, "workbook changed"):
            reconcile(b"not a workbook", {"publisher_table_sha256": "0"*64})

    def test_dtd_rejected_even_for_hash_matched_workbook(self):
        stream = BytesIO()
        with ZipFile(stream, "w") as archive:
            archive.writestr("xl/sharedStrings.xml",
                             b'<!DOCTYPE sst [<!ENTITY test "unsafe">]><sst>&test;</sst>')
        raw = stream.getvalue()
        with self.assertRaises(DTDForbidden):
            reconcile(raw, {"publisher_table_sha256": hashlib.sha256(raw).hexdigest()})
