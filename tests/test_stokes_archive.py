import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from dustphysics.stokes_archive import StokesArchive


class StokesArchiveTests(unittest.TestCase):
    def test_disk_spool_and_standard_archive(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            archive=StokesArchive(p)
            a=np.arange(8).reshape(1,2,4)
            archive["first"]=a
            a[:]=0
            self.assertTrue((p/"stokes-arrays/first.npy").exists())
            mapped=archive.read("first")
            np.testing.assert_array_equal(mapped,np.arange(8).reshape(1,2,4))
            self.assertFalse(mapped.flags.writeable)
            del mapped
            with self.assertRaises(ValueError):
                archive["first"]=a
            archive.update({"second":a})
            archive.finish()
            self.assertFalse((p/"stokes-arrays").exists())
            with np.load(p/"stokes.npz",allow_pickle=False) as data:
                np.testing.assert_array_equal(data["first"],np.arange(8).reshape(1,2,4))
                np.testing.assert_array_equal(data["second"],a)
