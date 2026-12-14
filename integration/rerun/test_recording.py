"""Real Rerun serialization smoke test; small explicit numerical fixture."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
import rerun as rr
from benchmarks.record_plume import log_camera_geometry,log_density,log_band_report,load_camera_reports
from dustphysics.coupling import UniformGrid
from dustphysics.stokes_archive import StokesArchive


class RerunRecordingTests(unittest.TestCase):
    def test_native_band_and_density_recording(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            out=root/"preview.rrd"
            view={"camera_m":[2.,0.,1.],"target_m":[0.,0.,1.]}
            imaging={"camera_up":[0,0,1],"film_width":3,"film_height":2,
                     "horizontal_fov_deg":40}
            evidence=root/"band"
            evidence.mkdir()
            arrays=StokesArchive(evidence)
            channels=[]
            for i,name in enumerate(("R","G","B")):
                prefix="condition0_"+name
                channels.append({"channel":name,"array_prefix":prefix})
                for component in ("observed","clean","dust_source"):
                    frame=np.zeros((2,3,4))
                    frame[...,0]=(i+1)*.1
                    arrays[prefix+"_"+component]=frame
            arrays.finish()
            (evidence/"stokes.npz").rename(evidence/"band_stokes.npz")
            report={"objective":"cloud","mode":"visible","profile":"fixture",
                    "configuration":{"imaging":imaging,"views":[view]},
                    "response":{"wavelengths_nm":[470,520,660],"channels":["R","G","B"]},
                    "snapshot":{"inventory":{"time_s":.49,"snapshot_sha256":"fixture"}},
                    "input_provenance":{},"radiance_units":"relative spectral integral in metres",
                    "radiation_component":"external_scattering",
                    "conditions":[{"view":view,"scenario":{"name":"fixture"},
                    "illumination":{},"loading_factor":1.,"spectral_loading_factors":[1.,1.,1.],
                    "spectral_tau":[.1,.2,.3],"channels":channels}]}
            (evidence/"report.json").write_text(json.dumps(report))
            loaded=load_camera_reports([evidence],max_archive_bytes=2**20)
            self.assertEqual(len(loaded[.49]),1)
            rr.init("DustPhysics native smoke",strict=True)
            rr.save(str(out))
            try:
                rr.set_time("physical_time",duration=.49)
                rr.log("world",rr.ViewCoordinates.RIGHT_HAND_Z_UP,static=True)
                log_camera_geometry(rr,"world/camera",view,imaging)
                log_density(rr,UniformGrid((0,0,0),(1,1,1),(2,1,1)),
                            np.array([[.5,.5,.5],[1.5,.5,.5]]),
                            np.array([1e-9,2e-9]),alpha_reference=1e-8)
                self.assertEqual(log_band_report(rr,*loaded[.49][0],
                    max_frame_bytes=2**20,rgb_white=1.),1)
                rr.get_global_data_recording().flush()
            finally:
                rr.disconnect()
            self.assertGreater(out.stat().st_size,100)
