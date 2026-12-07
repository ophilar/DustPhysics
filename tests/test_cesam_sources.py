import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from scripts.fetch_cesam_sources import acquire
from scripts.source_acquisition import fetch_source


class CesamSourceTests(unittest.TestCase):
    def test_reject_non_https_or_unapproved_host(self):
        for url in ("http://example.org/a", "https://other.org/a",
                    "https://user@example.org/a", "https://example.org:8443/a"):
            with self.assertRaisesRegex(ValueError, "endpoint"):
                fetch_source(url, allowed_hosts={"example.org"}, max_download_bytes=10)

    def test_cad_keeps_manifest_not_geometry(self):
        buffer = BytesIO()
        with ZipFile(buffer, "w") as archive:
            archive.writestr("chamber.stp", b"fixture only")
        with TemporaryDirectory() as directory:
            output = Path(directory)/"cad"
            with patch("scripts.fetch_cesam_sources.fetch_source", return_value=(buffer.getvalue(), "https://www.eurochamp.org/test")):
                report = acquire("cad", output, max_download_bytes=1000, max_uncompressed_bytes=1000)
            self.assertEqual(report["members"][0]["name"], "chamber.stp")
            self.assertEqual([p.name for p in output.iterdir()], ["source.json"])

    def test_reject_invalid_pdf(self):
        with TemporaryDirectory() as directory:
            with patch("scripts.fetch_cesam_sources.fetch_source", return_value=(b"not a PDF", "https://media.springernature.com/test")):
                with self.assertRaisesRegex(ValueError, "PDF"):
                    acquire("supplement", Path(directory)/"supp", max_download_bytes=1000, max_uncompressed_bytes=1000)
