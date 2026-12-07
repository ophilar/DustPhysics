import unittest
import tarfile
import io
import tempfile
from pathlib import Path
from scripts.fetch_ddscat import select_archive, extract_source, verify_source

class DDSCATSourceTests(unittest.TestCase):
    def test_latest_official_source_only(self):
        html = '''<a href="/local--files/downloads/ddscat7.3.3_200717.tgz">old</a>
        <a href="https://ddscat.wdfiles.com/local--files/downloads/ddscat7.3.4_250505.tgz">source</a>
        <a href="/downloads/ddscat7.3.4_examples_250505.tgz">examples</a>
        <a href="https://example.com/ddscat9.0.0_260101.tgz">untrusted</a>'''
        self.assertEqual(select_archive(html),"https://ddscat.wdfiles.com/local--files/downloads/ddscat7.3.4_250505.tgz")

    def test_missing_source_fails(self):
        with self.assertRaises(ValueError):
            select_archive("<html>Unavailable</html>")

    def test_archive_limits_and_links(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            archive = root / "source.tgz"
            with tarfile.open(archive, "w:gz") as bundle:
                entry = tarfile.TarInfo("source.txt")
                entry.size = 2
                bundle.addfile(entry, io.BytesIO(b"ab"))
            with self.assertRaisesRegex(ValueError, "budget"):
                extract_source(archive, root / "out", max_bytes=1, max_members=10)
            with tarfile.open(archive, "w:gz") as bundle:
                entry = tarfile.TarInfo("link")
                entry.type = tarfile.SYMTYPE
                entry.linkname = "/etc/passwd"
                bundle.addfile(entry)
            with self.assertRaisesRegex(ValueError, "Unsafe"):
                extract_source(archive, root / "out", max_bytes=100, max_members=10)

    def test_unreviewed_source_rejected(self):
        with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
            verify_source(b"unexpected source")
