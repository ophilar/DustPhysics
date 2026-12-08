import unittest
import tempfile
from pathlib import Path

from benchmarks.vehicle_dust import injections, foam_dictionary_path, refine_parcel_rate, expand_size_distribution


class VehicleDustSourceTests(unittest.TestCase):
    def config(self):
        return {"end_time_s":5,"delta_t_s":0.01,"write_interval_s":0.1,
                "air_density_kg_m3":1.2,"particle_density_kg_m3":2650,
                "sources":[{"position_m":[3.1,0.8,0.1],"velocity_m_s":[3,0,4],
                            "start_s":0,"duration_s":4,"diameter_m":5e-6,
                            "mass_flux_kg_s":0.001,"parcels_per_second":100}]}

    def test_native_source_preserves_mass_and_velocity(self):
        config=self.config()
        models,mass=injections(config)
        self.assertAlmostEqual(mass,0.004)
        self.assertIn("type coneInjection;",models)
        self.assertIn("massFlowRate 0.001;",models)
        self.assertIn("Umag 5;",models)
        self.assertIn("uniformParcelSize volume;",models)
        self.assertIn("thetaOuter 0;",models)

    def test_parcel_refinement_preserves_physical_source(self):
        config=self.config()
        refined=refine_parcel_rate(config,8)
        self.assertEqual(refined["sources"][0]["parcels_per_second"],800)
        self.assertEqual(config["sources"][0]["parcels_per_second"],100)
        refined["sources"][0]["parcels_per_second"]=100
        self.assertEqual(refined,config)
        _,mass=injections(config)
        _,new_mass=injections(refine_parcel_rate(config,8))
        self.assertEqual(mass,new_mass)
        for factor in (0,-1,1.5,True):
            with self.assertRaises(ValueError):
                refine_parcel_rate(config,factor)

    def test_invalid_sources_rejected(self):
        for key,value in (("diameter_m",0),("velocity_m_s",[0,0,0]),
                          ("mass_flux_kg_s",-1),("duration_s",6),
                          ("position_m",[0,1,float("nan")])):
            config=self.config()
            config["sources"][0][key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):
                injections(config)

    def test_foam_dictionary_must_belong_to_upstream(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            upstream=root/"upstream"
            appbin=upstream/"bin"
            appbin.mkdir(parents=True)
            binary=appbin/"foamDictionary"
            binary.write_text("test file")
            binary.chmod(0o700)
            self.assertEqual(foam_dictionary_path(upstream,appbin),str(binary.resolve()))
            other=root/"other"
            other.mkdir()
            (other/"foamDictionary").symlink_to(binary)
            with self.assertRaises(ValueError):
                foam_dictionary_path(upstream,Path("bin"))
            binary.unlink()
            outside=other/"native"
            outside.write_text("test file")
            outside.chmod(0o700)
            binary.symlink_to(outside)
            with self.assertRaisesRegex(ValueError,"Untrusted"):
                foam_dictionary_path(upstream,appbin)

    def test_literature_mass_distribution(self):
        import json
        from math import fsum
        source=Path(__file__).resolve().parents[1]/"benchmarks/vehicle-dust-source-broad.json"
        config=json.loads(source.read_text())
        for bins in (4,8,16):
            expanded=expand_size_distribution(config,bins_per_band=bins)
            rows=expanded["sources"]
            self.assertEqual(len(rows),2*4*bins)
            total=fsum(row["mass_flux_kg_s"] for row in rows)
            self.assertAlmostEqual(fsum(row["mass_flux_kg_s"] for row in rows if row["diameter_m"]<2.5e-6)/total,0.05)
            self.assertAlmostEqual(total,0.002)
            self.assertAlmostEqual(fsum(row["mass_flux_kg_s"] for row in rows if row["diameter_m"]>10e-6)/total,0.6)
            self.assertAlmostEqual(fsum(row["mass_flux_kg_s"] for row in rows if row["diameter_m"]>20e-6)/total,0.2)
            self.assertAlmostEqual(injections(expanded)[1],0.012)
            self.assertAlmostEqual(fsum(row["parcels_per_second"] for row in rows),4000)
