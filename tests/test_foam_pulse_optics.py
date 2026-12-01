import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from math import pi
from benchmarks.foam_pulse_optics import snapshot_paths,snapshot_optics
from dustphysics.coupling import Parcel, UniformGrid, MaterialSample


class PulseOpticsTests(unittest.TestCase):
    def test_time_mapping_from_native_log_not_filename(self):
        with TemporaryDirectory() as directory:
            base=Path(directory)
            clouds=base/"VTK/lagrangian/cloud"
            clouds.mkdir(parents=True)
            for name in ("cloud_100.vtk","cloud_4.vtk"):
                (clouds/name).touch()
            log=base/"log.foamToVTK"
            log.write_text('Time: 0.01\n    Lagrangian: "/runner/VTK/lagrangian/cloud/cloud_100.vtk"\n'
                           'Time: 0.02\n    Lagrangian: "/runner/VTK/lagrangian/cloud/cloud_4.vtk"\n')
            result=snapshot_paths(base,(.01,.02))
            self.assertEqual(result[.01].name,"cloud_100.vtk")
            self.assertEqual(result[.02].name,"cloud_4.vtk")
            with self.assertRaises(ValueError):
                snapshot_paths(base,(.01,))
            (clouds/"extra.vtk").touch()
            with self.assertRaises(ValueError):
                snapshot_paths(base,(.01,.02))

    def test_same_population_for_both_bands_and_mass_gate(self):
        p=Parcel((.1,.1,.1),(0.,0.,0.),10e-6,100)
        grid=UniformGrid((0,0,0),(1,1,1),(2,1,1))
        samples=(MaterialSample(520e-9,1.5,.01),MaterialSample(10e-6,1.7,.1))
        mass=100*pi/6*(10e-6)**3*2650
        cells,report=snapshot_optics([p],[2650.],grid,samples,mass)
        self.assertEqual(set(cells),{(0,0,0)})
        self.assertEqual(len(report["integrated_cross_sections"]),2)
        self.assertAlmostEqual(report["suspended_mass_kg"],mass)
        self.assertGreater(report["max_cell_solid_fraction"],0.)
        with self.assertRaisesRegex(ValueError,"mass"):
            snapshot_optics([p],[2650.],grid,samples,2*mass)
        with self.assertRaisesRegex(ValueError,"density"):
            snapshot_optics([p],[1000.],grid,samples,mass)
        self.assertEqual(snapshot_optics([],[],grid,samples,0.)[0],{})
