import unittest
from benchmarks.vehicle_imaging import sparse_replay_budget


class SparseReplayBudgetTests(unittest.TestCase):
    def test_exact_budget_and_thermal_field(self):
        self.assertEqual(sparse_replay_budget(10,1000,native_temperature=False,tracking=None),
                         (480,520))
        self.assertEqual(sparse_replay_budget(10,1000,native_temperature=True,tracking=None),
                         (720,280))
        self.assertEqual(sparse_replay_budget(0,48,native_temperature=False,tracking=None),
                         (48,0))
        with self.assertRaisesRegex(ValueError,"optical transfer budget"):
            sparse_replay_budget(10,479,native_temperature=False,tracking=None)

    def test_requires_matched_global_tracking(self):
        with self.assertRaisesRegex(ValueError,"global tracking"):
            sparse_replay_budget(10,1000,native_temperature=False,
                                 tracking={"extremum_resolution":[2,1,1]})
        self.assertEqual(sparse_replay_budget(10,480,native_temperature=False,
                             tracking={"extremum_resolution":[1,1,1]}),(480,0))
        for invalid in (0, True, -1, 1.5):
            with self.assertRaises(ValueError):
                sparse_replay_budget(10,invalid,native_temperature=False,tracking=None)
