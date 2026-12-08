from io import BytesIO
from zipfile import ZipFile
import unittest
import numpy as np
from dustphysics.stokes_archive import load_stokes_frame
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
            np.testing.assert_array_equal(load_stokes_frame(archive,"frame",max_frame_bytes=1024,shape=frame.shape),frame)
            with self.assertRaises(ValueError):
                load_stokes_frame(archive,"frame",max_frame_bytes=1024,shape=(3,2,4))

    def test_large_declared_frame_rejected_without_payload(self):
        data=BytesIO()
        header=BytesIO()
        np.lib.format.write_array_header_1_0(header,{"descr":"<f8","fortran_order":False,"shape":(1000000,1000000,4)})
        with ZipFile(data,"w") as archive:
            archive.writestr("frame.npy",header.getvalue())
        with ZipFile(data) as archive, self.assertRaisesRegex(ValueError,"byte budget"):
            load_stokes_frame(archive,"frame",max_frame_bytes=1024)

    def test_cuda_requires_reviewed_wheel_before_input_read(self):
        with self.assertRaisesRegex(ValueError,"reviewed native wheel"):
            render_snapshot("absent-scene","absent-optics","absent-output",
                            variant=CUDA_VARIANT,seed=42)

    def test_aggregate_planetary_budget(self):
        from dustphysics.planetary_scene import render_budget
        scene={"camera":{"width":8,"height":4,"spp":10}}
        self.assertEqual(render_budget(scene,3,max_samples=960,max_stokes_bytes=3072)["primary_samples"],960)
        for samples,size in ((959,3072),(960,3071)):
            with self.assertRaisesRegex(ValueError,"Aggregate"):
                render_budget(scene,3,max_samples=samples,max_stokes_bytes=size)



    def test_map_reader_allows_undefined_angles_but_checks_shape(self):
        from dustphysics.stokes_archive import load_float_array
        data=BytesIO()
        payload=BytesIO()
        np.save(payload,np.array([[np.nan,1.]]),allow_pickle=False)
        with ZipFile(data,"w") as archive:
            archive.writestr("map.npy",payload.getvalue())
        with ZipFile(data) as archive:
            self.assertTrue(np.isnan(load_float_array(archive,"map",shape=(1,2),max_frame_bytes=16,allow_nan=True)[0,0]))
            with self.assertRaises(ValueError):
                load_float_array(archive,"map",shape=(2,1),max_frame_bytes=16,allow_nan=True)
            with self.assertRaises(ValueError):
                load_float_array(archive,"map",shape=(1,2),max_frame_bytes=16)
