from io import BytesIO
from zipfile import ZipFile
import unittest
import numpy as np
from benchmarks.cloud_band_integration import load_frame
from dustphysics.planetary_scene import render_snapshot
from dustphysics.imaging import CUDA_VARIANT


class SpectralArchiveTests(unittest.TestCase):
    def test_frame_header_is_validated_before_loading(self):
        data=BytesIO()
        frame=np.zeros((2,3,4),dtype=np.float64)
        payload=BytesIO()
        np.save(payload,frame,allow_pickle=False)
        with ZipFile(data,"w") as archive:
            archive.writestr("frame.npy",payload.getvalue())
        with ZipFile(data) as archive:
            np.testing.assert_array_equal(load_frame(archive,"frame",frame.shape),frame)
            with self.assertRaises(ValueError):
                load_frame(archive,"frame",(3,2,4))

    def test_cuda_requires_reviewed_wheel_before_input_read(self):
        with self.assertRaisesRegex(ValueError,"reviewed native wheel"):
            render_snapshot("absent-scene","absent-optics","absent-output",
                            variant=CUDA_VARIANT,seed=42)
