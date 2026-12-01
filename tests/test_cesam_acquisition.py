import hashlib
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from scripts.acquire_cesam_measurements import acquire, distribution_plan

DOI="10.25326/FAJB-0944"
UUID="a855180e-99aa-453f-8705-184114cb0936"
DATA={"a.edf":b"EDF test fixture", "b.edf":b"second fixture", "c.pdf":b"%PDF-1.0 test"}


def report():
    files=[{"data_format":name.split(".")[-1].upper(),
            "dataset_url":f"http://eurochamp.ipsl.upmc.fr/datacenter-rest/data/{UUID}/{name}",
            "access_restriction":{"restricted":False},
            "transfersize":{"unit":"B","size":len(raw)}} for name,raw in DATA.items()]
    record={"identification":{"identifier":{"pid":"https://doi.org/"+DOI.lower()}},
            "dataset_metadata":{"repository":{"repository_id":"ASC"}},
            "facility":{"name":"CESAM"},"usage_information":{"data_licence":"CC-BY-4.0"},
            "distribution_information":files}
    digest=hashlib.sha256(json.dumps(record,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
    return {"identity":{"doi":DOI,"landing_url":"https://data.eurochamp.org/#/datasets/"+UUID},
            "documents":[{"record":record,"sha256":digest}]}


class AcquisitionTests(unittest.TestCase):
    def test_catalog_identity_and_https_upgrade(self):
        plans,_,_=distribution_plan(report(),expected_doi=DOI)
        self.assertEqual(len(plans),3)
        self.assertTrue(all(p["https_url"].startswith("https://") for p in plans))
        with self.assertRaisesRegex(ValueError,"identity"):
            distribution_plan(report(),expected_doi="other")

    def test_record_tampering_rejected(self):
        source=report()
        source["documents"][0]["record"]["distribution_information"][0]["dataset_url"]="https://other.org/a.edf"
        with self.assertRaisesRegex(ValueError,"hash"):
            distribution_plan(source,expected_doi=DOI)

    def test_verified_download_and_partial_failure(self):
        def fetch(url,**kwargs):
            return DATA[url.rsplit("/",1)[-1]],url
        with TemporaryDirectory() as folder:
            root=Path(folder)
            with patch("scripts.acquire_cesam_measurements.fetch_source",side_effect=fetch):
                result=acquire(report(),root/"good",expected_doi=DOI)
            self.assertTrue(result["passed"])
            self.assertEqual((root/"good/a.edf").read_bytes(),DATA["a.edf"])
            def incomplete(url,**kwargs):
                return (b"x",url) if url.endswith("a.edf") else fetch(url,**kwargs)
            with patch("scripts.acquire_cesam_measurements.fetch_source",side_effect=incomplete):
                result=acquire(report(),root/"partial",expected_doi=DOI)
            self.assertFalse(result["passed"])
            self.assertFalse((root/"partial/a.edf").exists())
            self.assertTrue((root/"partial/b.edf").exists())
