import unittest

from benchmarks.vehicle_dust import injections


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

    def test_invalid_sources_rejected(self):
        for key,value in (("diameter_m",0),("velocity_m_s",[0,0,0]),
                          ("mass_flux_kg_s",-1),("duration_s",6),
                          ("position_m",[0,1,float("nan")])):
            config=self.config()
            config["sources"][0][key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):
                injections(config)
