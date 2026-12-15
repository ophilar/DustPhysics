import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

from benchmarks.record_plume import recording_file


class RecordingPublicationTests(unittest.TestCase):
    def renderer(self):
        rr=Mock()
        rr.save.side_effect=lambda path,**kw:Path(path).write_bytes(b'recording')
        return rr

    def test_publish_after_disconnect(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            output=root/'result.rrd'
            rr=self.renderer()
            with recording_file(rr,output):
                self.assertFalse(output.exists())
            self.assertEqual(output.read_bytes(),b'recording')
            self.assertEqual(list(root.iterdir()),[output])
            rr.disconnect.assert_called_once()
            rr.get_global_data_recording.return_value.flush.assert_called_once()
            with self.assertRaises(FileExistsError):
                with recording_file(rr,output):
                    self.fail('Existing recording must be preserved')

    def test_all_failed_recording_stages_clean_up(self):
        for stage in ('save','body','flush','disconnect'):
            with self.subTest(stage=stage), TemporaryDirectory() as tmp:
                root=Path(tmp)
                rr=self.renderer()
                def fail_save(path,**kw):
                    Path(path).write_bytes(b'partial')
                    raise OSError('save failed')
                if stage=='save':
                    rr.save.side_effect=fail_save
                elif stage=='flush':
                    rr.get_global_data_recording.return_value.flush.side_effect=OSError('flush failed')
                elif stage=='disconnect':
                    rr.disconnect.side_effect=OSError('disconnect failed')
                with self.assertRaises(OSError):
                    with recording_file(rr,root/'result.rrd'):
                        if stage=='body':
                            raise OSError('body failed')
                rr.disconnect.assert_called_once()
                self.assertEqual(list(root.iterdir()),[])

    def test_publication_collision_preserves_other_recording(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            output=root/'result.rrd'
            rr=self.renderer()
            def collision(source,destination):
                destination.write_bytes(b'other recording')
                raise FileExistsError(destination)
            with patch('benchmarks.record_plume.os.link',side_effect=collision):
                with self.assertRaises(FileExistsError):
                    with recording_file(rr,output):
                        pass
            self.assertEqual(output.read_bytes(),b'other recording')
            self.assertEqual(list(root.iterdir()),[output])
