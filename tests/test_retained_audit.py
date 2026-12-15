import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from benchmarks.foam_mass_history import RETAINED_SCOPE, read_retained_audit


class RetainedAuditTests(unittest.TestCase):
    def test_exact_identity_and_boolean_admission(self):
        with TemporaryDirectory() as directory:
            path=Path(directory)/'audit.json'
            digest='a'*64
            valid=dict(passed=True,scope=RETAINED_SCOPE,source_sha256=digest)
            raw=json.dumps(valid).encode()
            path.write_bytes(raw)
            self.assertEqual(read_retained_audit(path,native_log_sha256=digest),
                             (valid,hashlib.sha256(raw).hexdigest()))
            for change in ({'passed':False},{'passed':1},{'passed':'true'},
                           {'scope':'other'},{'source_sha256':'b'*64}):
                path.write_text(json.dumps(valid|change))
                with self.assertRaisesRegex(ValueError,'exact native log'):
                    read_retained_audit(path,native_log_sha256=digest)
            path.write_text('[]')
            with self.assertRaises(ValueError):
                read_retained_audit(path,native_log_sha256=digest)
