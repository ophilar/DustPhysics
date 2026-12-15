import unittest
from types import SimpleNamespace
from unittest.mock import patch

from benchmarks.vehicle_imaging import prepare_replay_models


class ReplayPreparationTests(unittest.TestCase):
    def test_cloud_never_builds_clean_volume(self):
        model=SimpleNamespace(volume=SimpleNamespace(extinction=SimpleNamespace(nbytes=8),
            albedo=SimpleNamespace(nbytes=8),index=SimpleNamespace(nbytes=12)),weight_bytes=4)
        counts={(1,2,3):{1e-6:2.}}
        options=dict(cloud=True,phase_settings={"max_weight_bytes":400},preparation=None,
                     native_temperature=False,tracking=None)
        sample=SimpleNamespace(wavelength_m=520e-9)
        for budget in (None,1000):
            with patch('benchmarks.vehicle_imaging.spatial_phase_medium',return_value=model) as phase, \
                 patch('dustphysics.coupling.cell_diameter_counts',return_value=counts) as bins:
                dusty,clean,transfer,receipt=prepare_replay_models([],None,sample,
                    sparse_transfer_budget=budget,**options)
                self.assertIs(dusty,model)
                self.assertIsNone(clean)
                self.assertIsNone(receipt["clean_model_seconds"])
                phase.assert_called_once()
                self.assertEqual(bins.call_count,int(budget is not None))
                if budget is not None:
                    self.assertEqual(phase.call_args.args[0],{(0,(1,2,3)):{1e-6:2.}})
                    self.assertTrue(phase.call_args.kwargs["hierarchical"])
                    self.assertEqual(transfer,48)

    def test_target_sparse_clean_model_stays_sparse(self):
        model=SimpleNamespace(volume=SimpleNamespace(extinction=SimpleNamespace(nbytes=8),
            albedo=SimpleNamespace(nbytes=8),index=SimpleNamespace(nbytes=12)),weight_bytes=4)
        with patch('benchmarks.vehicle_imaging.spatial_phase_medium',return_value=model) as phase, \
             patch('dustphysics.coupling.cell_diameter_counts',return_value={(1,2,3):{1e-6:2.}}):
            _,clean,transfer,receipt=prepare_replay_models([],None,
                SimpleNamespace(wavelength_m=520e-9),cloud=False,
                phase_settings={"max_weight_bytes":400},preparation=None,
                native_temperature=False,tracking=None,sparse_transfer_budget=1000)
            self.assertIs(clean,model)
            self.assertEqual(phase.call_count,2)
            self.assertEqual(phase.call_args.args[0],{})
            self.assertTrue(phase.call_args.kwargs["hierarchical"])
            self.assertEqual(transfer,48)
            self.assertGreaterEqual(receipt["clean_model_seconds"],0.)
