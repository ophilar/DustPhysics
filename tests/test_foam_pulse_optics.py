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

    def test_selected_published_nodes_use_exact_decimal_conversion(self):
        import json
        from decimal import Decimal
        from unittest.mock import patch
        from dustphysics.longwave_data import GRID, DustIndexRow
        from benchmarks.foam_pulse_optics import spectrum
        rows=tuple(DustIndexRow(MaterialSample(float(w*Decimal("0.000001")),1.5,.01),.02,.003)
                   for w in GRID)
        with TemporaryDirectory() as directory:
            short=Path(directory)/"short.json"
            short.write_text(json.dumps({"doi":"fixture","publisher_table_sha256":"a"*64,"wavelengths_nm":[470,520,660],
                "samples":[{"name":"Niger","n_sw":1.5,"sigma_n_sw":.02,"k":[.01,.01,.01],"sigma_k":[.001,.002,.003]}]}))
            with patch("benchmarks.foam_pulse_optics.read_original_tables",
                       return_value=({"archive_sha256":"fixture"},{"Niger":rows})):
                samples,provenance=spectrum(short,Path(directory)/"unused.zip")
            self.assertEqual([s.wavelength_m for s in samples[3:]],[8e-6,10e-6,12e-6,14e-6])
            self.assertEqual(provenance["shortwave"]["status"],"publisher Table 4 reconciled; spectral mean n")
            self.assertEqual(provenance["shortwave"]["publisher_table_sha256"],"a"*64)
            self.assertEqual([row["sigma_k"] for row in provenance["shortwave"]["selected_sigma_k"]],[.001,.002,.003])


    def test_vehicle_export_includes_initial_time(self):
        import json
        from argparse import Namespace
        from benchmarks.vehicle_sightlines import resolve_snapshot
        with TemporaryDirectory() as directory:
            base=Path(directory)
            clouds=base/"VTK/lagrangian/cloud"
            clouds.mkdir(parents=True)
            (base/"dust-source.json").write_text(json.dumps(
                {"end_time_s":1.,"write_interval_s":.5,"delta_t_s":.01}))
            lines=[]
            for time,index in ((0,0),(.5,50),(1,100)):
                name=f"cloud_{index}.vtk"
                (clouds/name).touch()
                lines.append(f'Time: {time}\n    Lagrangian: "/runner/VTK/lagrangian/cloud/{name}"\n')
            (base/"log.foamToVTK").write_text("".join(lines))
            args=Namespace(artifact=base,snapshot=None,time_s=None,native_log=None)
            resolve_snapshot(args)
            self.assertEqual(args.time_s,.99)
            self.assertEqual(args.snapshot_label_s,1.)
            self.assertEqual([row[:2] for row in args.snapshot_series],[(.5,.49),(1.,.99)])
            self.assertEqual(args.snapshot,clouds/"cloud_100.vtk")
