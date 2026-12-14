import json
import unittest
from pathlib import Path
from benchmarks.vehicle_imaging import acquisition_profile,confirmation_resource_usage
from benchmarks.compare_native_renderers import expected_groups,raw_groups,check_groups


class NativeThermalProfileTests(unittest.TestCase):
    def test_native_temperature_requires_actual_loading_and_budgets_two_passes(self):
        config=json.loads(Path("benchmarks/vehicle-sightlines.json").read_text())
        profile="cloud_broad_native_thermal"
        resolved,controls=acquisition_profile(config,"thermal",profile)
        settings=resolved["imaging"]
        self.assertEqual(settings["cloud"]["temperature_cases"],
                         [{"name":"native_temperature","environment_k":293.15}])
        rays=[{"name":settings["loading_reference_view"],"spectrum":[
            {"wavelength_m":settings["loading_reference_wavelength_m"],"optical_depth":.5}]}]
        usage=confirmation_resource_usage(resolved,"thermal",profile,rays,4,2)
        self.assertEqual(usage["primary_samples"],len(config["views"])*160*120*16*4*2*2)
        report={"configuration":resolved,"mode":"thermal","profile":profile,
                "reference_loading_rays":rays,"objective":"cloud","wavelength_nm":10000,
                "views":[{} for view in config["views"]]}
        expected=expected_groups(report)
        self.assertEqual(len(expected),2*len(config["views"]))
        names=[f"{prefix.rsplit('_',1)[0]}_seed{seed}_{prefix.rsplit('_',1)[1]}"
               for prefix,seeds in expected.items() for seed in seeds]
        check_groups(raw_groups(names),report)
        with self.assertRaises(ValueError):
            check_groups(raw_groups([name for name in names if not name.endswith("_emission")]),report)
        with self.assertRaises(ValueError):
            acquisition_profile(config,"visible",profile)
