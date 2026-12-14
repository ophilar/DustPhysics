import unittest
from decimal import Decimal
from benchmarks.plume_mvp import selected_labels


class PreviewSelectionTests(unittest.TestCase):
    def test_final_only_default_and_exact_native_labels(self):
        series=[{"snapshot_label_s":.5,"time_s":.49},
                {"snapshot_label_s":1.,"time_s":.99}]
        self.assertEqual(selected_labels(series,None,False),{1.})
        self.assertEqual(selected_labels(series,[Decimal(".5")],False),{.5})
        self.assertEqual(selected_labels(series,None,True),{.5,1.})
        for labels in ([Decimal(".49")],[Decimal(".5"),Decimal(".5")]):
            with self.assertRaises(ValueError):
                selected_labels(series,labels,False)
