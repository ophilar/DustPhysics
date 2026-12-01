import unittest
from scripts.discover_cesam_files import discover


class CesamDiscoveryTests(unittest.TestCase):
    def test_only_matching_identity_and_deduplication(self):
        identity={"identifiers":("10.25326/FAJB-0944","https://doi.org/10.25326/FAJB-0944")}
        doc={"identification":{"pid":"10.25326/fajb-0944"},"distribution":{"files":[]}}
        report=discover(identity,lambda pid:iter([doc,{"other":"Niger"}]))
        self.assertEqual(len(report["documents"]),1)
        self.assertEqual(len(report["attempts"]),2)
        self.assertFalse(report["attempts"][0]["hits"][1]["identity_matched"])

    def test_record_budget_is_enforced(self):
        with self.assertRaisesRegex(ValueError,"budget"):
            discover({"identifiers":("id",)},lambda pid:iter([{},{}]),max_per_identifier=1)

    def test_no_approximate_identity_match(self):
        report=discover({"identifiers":("abc",)},lambda pid:iter([{"pid":"abcd"}]))
        self.assertEqual(report["documents"],[])
