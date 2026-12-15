import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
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

    def test_failed_array_write_can_be_retried(self):
        with TemporaryDirectory() as tmp:
            archive=StokesArchive(Path(tmp))
            def interrupted(stream,*args,**kwargs):
                stream.write(b"incomplete")
                raise OSError("disk full")
            with patch("dustphysics.stokes_archive.np.save",side_effect=interrupted):
                with self.assertRaisesRegex(OSError,"disk full"):
                    archive["frame"]=np.ones((1,1,4))
            self.assertFalse((archive.spool/"frame.npy").exists())
            self.assertNotIn("frame",archive.names)
            archive["frame"]=np.ones((1,1,4))
            archive.finish()
            with np.load(Path(tmp)/"stokes.npz",allow_pickle=False) as data:
                np.testing.assert_array_equal(data["frame"],np.ones((1,1,4)))

    def test_compression_failure_preserves_spool_and_allows_retry(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            archive=StokesArchive(p)
            archive["frame"]=np.ones((1,1,4))
            with patch("dustphysics.stokes_archive.ZipFile.write",side_effect=OSError("write failed")):
                with self.assertRaisesRegex(OSError,"write failed"):
                    archive.finish()
            self.assertFalse((p/"stokes.npz").exists())
            self.assertFalse((p/"stokes.partial.npz").exists())
            np.testing.assert_array_equal(archive.read("frame"),np.ones((1,1,4)))
            archive.finish()
            self.assertTrue((p/"stokes.npz").exists())

    def test_publication_collision_preserves_existing_evidence(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            archive=StokesArchive(p)
            archive["frame"]=np.ones((1,1,4))
            final=p/"stokes.npz"
            def collision(source,destination):
                destination.write_bytes(b"existing evidence")
                raise FileExistsError(destination)
            with patch("dustphysics.stokes_archive.os.link",side_effect=collision):
                with self.assertRaises(FileExistsError):
                    archive.finish()
            self.assertEqual(final.read_bytes(),b"existing evidence")
            self.assertFalse((p/"stokes.partial.npz").exists())
            self.assertTrue((archive.spool/"frame.npy").exists())
            with self.assertRaises(FileExistsError):
                archive.finish()
            self.assertEqual(final.read_bytes(),b"existing evidence")
            final.unlink()
            partial=p/"stokes.partial.npz"
            partial.write_bytes(b"other writer")
            with self.assertRaises(FileExistsError):
                archive.finish()
            self.assertEqual(partial.read_bytes(),b"other writer")
