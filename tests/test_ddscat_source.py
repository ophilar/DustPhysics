import unittest
from scripts.fetch_ddscat import select_archive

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
