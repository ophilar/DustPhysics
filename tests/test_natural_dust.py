import tempfile,unittest
from pathlib import Path
from benchmarks.natural_dust import evaluate

class NaturalDustTests(unittest.TestCase):
    def test_source_samples_and_passivity(self):
        source=Path(__file__).resolve().parents[1]/"reference/data/di-biagio-2019-table4.json"
        with tempfile.TemporaryDirectory() as temp:
            report=evaluate(source,Path(temp)/"result.json",[1e-7])
            self.assertEqual(len(report["results"]),133)
            for row in report["results"]:
                self.assertEqual(len(row["scenarios"]),3)
                for s in row["scenarios"]:
                    self.assertGreaterEqual(s["single_scattering_albedo"],0)
                    self.assertLessEqual(s["single_scattering_albedo"],1)
