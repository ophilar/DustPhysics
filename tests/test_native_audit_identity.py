import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import unittest

from benchmarks.foam_mass_history import RETAINED_SCOPE
from benchmarks.vehicle_sightlines import iter_audited_vehicle


class NativeAuditIdentityTests(unittest.TestCase):
    def test_stream_reuses_exact_validated_identity(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            log=root/'log.foamRun'
            log.write_bytes(b'native fixture')
            digest=hashlib.sha256(log.read_bytes()).hexdigest()
            report=dict(passed=True,scope=RETAINED_SCOPE,source_sha256=digest,
                        states=[{'time_s':1.},{'time_s':2.}],
                        parcel_counts=[{'time_s':1.,'total':0},{'time_s':2.,'total':0}])
            audit=root/'audit.json'
            raw=json.dumps(report).encode()
            audit.write_bytes(raw)
            args=SimpleNamespace(artifact=None,snapshot=root/'state.vtk',time_s=1.,
                                 native_log=log,mass_audit=audit)
            with patch('benchmarks.vehicle_sightlines.audited_snapshot',return_value=((),{})) as read, \
                 patch('benchmarks.vehicle_sightlines.sha256_file',return_value=digest) as fingerprint:
                self.assertEqual(list(iter_audited_vehicle(args)),[((),{})])
                self.assertEqual(args.audit_identity,(hashlib.sha256(raw).hexdigest(),digest))
                fingerprint.assert_called_once_with(log)
                read.assert_called_once()
                for changed in (report|{'states':report['states']+[{'time_s':1.}]},
                                report|{'parcel_counts':report['parcel_counts'][:1]}):
                    audit.write_text(json.dumps(changed))
                    with self.assertRaisesRegex(ValueError,'unique matching'):
                        list(iter_audited_vehicle(args))
                audit.write_bytes(raw)
                args.time_s=3.
                with self.assertRaisesRegex(ValueError,'Snapshot time missing'):
                    list(iter_audited_vehicle(args))
