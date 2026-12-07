import json
from argparse import Namespace
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from benchmarks.vehicle_sightlines import resolve_snapshot
from benchmarks.vehicle_imaging import loading_cases


class NativeSnapshotSelectionTests(unittest.TestCase):
    def test_select_actual_native_label_without_guessing_file_number(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            cloud=root/"VTK/lagrangian/cloud"
            cloud.mkdir(parents=True)
            (root/"dust-source.json").write_text(json.dumps(
                {"end_time_s":1.5,"delta_t_s":.01,"write_interval_s":.5}))
            lines=[]
            for label,file_id in ((0,14),(.5,6),(1,22),(1.5,9)):
                name=f"cloud_{file_id}.vtk"
                (cloud/name).write_text("fixture")
                lines.extend([f"Time: {label}",f'Lagrangian: "VTK/lagrangian/cloud/{name}"'])
            (root/"log.foamToVTK").write_text("\n".join(lines))
            def args(label):
                return Namespace(artifact=root,snapshot=None,time_s=None,native_log=None,
                                 artifact_time_label_s=label)
            earlier=args(Decimal("0.5"))
            resolve_snapshot(earlier)
            self.assertEqual(earlier.snapshot,cloud/"cloud_6.vtk")
            self.assertEqual(earlier.time_s,.49)
            self.assertEqual(earlier.snapshot_series[-1],(1.5,1.49,cloud/"cloud_9.vtk"))
            final=args(None)
            resolve_snapshot(final)
            self.assertEqual(final.snapshot,cloud/"cloud_9.vtk")
            self.assertEqual(final.time_s,1.49)
            for label in (Decimal("0"),Decimal(".2"),Decimal("2"),Decimal("NaN")):
                with self.assertRaises(ValueError):
                    resolve_snapshot(args(label))

    def test_reference_loading_multiplier_is_not_frame_normalization(self):
        def rays(tau):
            return [{"name":"reference","spectrum":[{"wavelength_m":520e-9,"optical_depth":tau}]}]
        final=loading_cases(rays(2.),"reference",520e-9,[10.])[-1]
        early_tau=.4
        self.assertEqual(final["factor"],5.)
        self.assertEqual(early_tau*final["factor"],2.)
