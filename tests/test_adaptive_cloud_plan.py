import unittest
from copy import deepcopy
from benchmarks.vehicle_imaging import acquisition_profile,cloud_condition_inventory,validate_confirmation_identity
from benchmarks.adaptive_cloud_plan import plan


class ConfirmationTests(unittest.TestCase):
    def fixture(self):
        config={"grid":{"origin_m":[0,0,0],"spacing_m":[1,1,1],"shape":[1,1,1]},
                "views":[{"name":"view"}],"imaging":{
                "film_width":1,"film_height":1,"phase":{"max_weight_bytes":4},
                "loading_reference_view":"view","loading_reference_wavelength_m":5.2e-7,
                "reference_optical_depths":[3.],"analyzer_angles_deg":[0],
                "profiles":{"fixture":{"objective":"cloud","modes":["visible"],
                            "loading_selection":[None],"grid_refinement":1,"film_refinement":1}},
                "visible":{"spp":10,"seeds":[1,2,3,4],"wavelengths_nm":[520],"illuminations":[{"name":"sun"}]}}}
        resolved,_=acquisition_profile(config,"visible","fixture")
        rays=[{"name":"view","spectrum":[{"wavelength_m":5.2e-7,"optical_depth":1.}]}]
        from benchmarks.vehicle_imaging import acquisition_conditions
        _,_,loads,lights,seeds=acquisition_conditions(resolved,"visible","fixture",rays)
        rows=[{"seed":seed,"unfiltered_radiance_sum":5.,"analyzers":[{"angle_deg":0,"filtered_radiance_sum":2.5}]} for seed in seeds]
        report={"complete":True,"objective":"cloud","mode":"visible","profile":"fixture",
                "configuration":resolved,"reference_loading_rays":rays,"wavelength_nm":520,
                "snapshot":{"hash":"test"},"native_variant":"scalar_mono_polarized","native_wheel":None,
                "views":[{"view":config["views"][0],"loading":loads[0],"illumination":lights[0],
                          "cloud_cases":[{"name":"external_scatter","array_prefix":"wave0_view0_load0_sun_scenario0",
                                          "replicates":rows}]}]}
        return config,report

    def test_confirmation_rejects_missing_conditions_and_wrong_snapshot(self):
        config,report=self.fixture()
        self.assertEqual(len(cloud_condition_inventory(report)),1)
        opts=dict(mode="visible",profile="fixture",rejection_halfwidth_pp=.1,
                  radiance_relative_halfwidth_percent=2.,min_batches=4,max_batches=32,seed=42,
                  max_primary_samples=10000,max_raw_array_bytes=100000)
        new,decision=plan(config,[report],**opts)
        controls=new["imaging"]["profiles"][decision["profile"]]
        self.assertFalse(set(controls["seeds"])&{1,2,3,4})
        identity=dict(snapshot=report["snapshot"],mode="visible",wavelength_nm=520,
                      variant=report["native_variant"],wheel=None)
        validate_confirmation_identity(controls,**identity)
        for mismatch in ({"snapshot":{}},{"wavelength_nm":660},{"mode":"thermal"}):
            with self.assertRaises(ValueError):
                validate_confirmation_identity(controls,**(identity|mismatch))
        broken=deepcopy(report)
        broken["views"][0]["cloud_cases"]=[]
        with self.assertRaisesRegex(ValueError,"Incomplete planned cloud condition"):
            plan(config,[broken],**opts)
        broken=deepcopy(report)
        broken["views"][0]["cloud_cases"][0]["replicates"][0]["analyzers"]=[]
        with self.assertRaises(ValueError):
            plan(config,[broken],**opts)


    def test_aggregate_budget_is_enforced_before_confirmation(self):
        config,report=self.fixture()
        opts=dict(mode="visible",profile="fixture",rejection_halfwidth_pp=.1,
                  radiance_relative_halfwidth_percent=2.,min_batches=4,max_batches=32,seed=42,
                  max_primary_samples=39,max_raw_array_bytes=100000)
        with self.assertRaisesRegex(ValueError,"Aggregate budget"):
            plan(config,[report],**opts)
        _,decision=plan(config,[report],**(opts|{"max_primary_samples":40}))
        self.assertEqual(decision["effective_max_batches"],4)
        self.assertEqual(decision["resource_usage"]["primary_samples"],40)


    def test_complete_spectral_pilot_and_integrated_output_budget(self):
        config,report=self.fixture()
        settings=config["imaging"]
        settings["visible"]["wavelengths_nm"]=[520,660]
        settings["cloud"]={"spectral_responses":{"visible":{"wavelengths_nm":[520,660],
                                                "response":[[1.],[1.]],"channels":["I"]}}}
        resolved,_=acquisition_profile(config,"visible","fixture")
        report.update(configuration=resolved,grid=resolved["grid"],packages={},
                      loading_model="fixture",radiance_units="normalized",
                      radiation_component="external_scattering")
        second=deepcopy(report)
        second["wavelength_nm"]=660
        opts=dict(mode="visible",profile="fixture",rejection_halfwidth_pp=.1,
                  radiance_relative_halfwidth_percent=2.,min_batches=4,max_batches=32,seed=42,
                  max_primary_samples=10000,max_raw_array_bytes=100000)
        _,decision=plan(config,[report,second],**opts)
        self.assertTrue(decision["spectral_precision_planned"])
        self.assertEqual(decision["pilot_conditions"],3)
        self.assertEqual(decision["resource_usage"]["primary_samples"],80)
        # Two monochromatic outputs plus one broadband output.
        self.assertEqual(decision["resource_usage"]["raw_array_bytes"],1144)
        with self.assertRaisesRegex(ValueError,"Duplicate pilot wavelength"):
            plan(config,[report,report],**opts)

    def test_progressive_executes_independent_confirmation_and_total_budget(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        import json
        from benchmarks.adaptive_cloud_plan import run_progressive
        config,report=self.fixture()
        calls=[]
        def render(resolved,name,wavelength,output):
            data=deepcopy(report)
            seeds=resolved["imaging"]["visible"]["seeds"]
            data.update(configuration=resolved,profile=name,wavelength_nm=wavelength)
            rows=data["views"][0]["cloud_cases"][0]["replicates"]
            data["views"][0]["cloud_cases"][0]["replicates"]=[dict(rows[0],seed=seed) for seed in seeds]
            calls.append(set(seeds))
            output.mkdir()
            (output/"report.json").write_text(json.dumps(data))
        options=dict(rejection_halfwidth_pp=.1,radiance_relative_halfwidth_percent=2.,
                     min_batches=4,max_batches=32,seed=42,
                     max_primary_samples=80,max_raw_array_bytes=100000)
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"progressive"
            result=run_progressive(config,mode="visible",profile="fixture",wavelengths=[520],
                reference_rays=report["reference_loading_rays"],output=path,render=render,options=options)
            self.assertTrue(result["precision_met"])
            self.assertEqual(result["resource_usage"]["primary_samples"],80)
            self.assertEqual(len(calls),2)
            self.assertFalse(calls[0]&calls[1])
            self.assertTrue((path/"progressive-result.json").exists())
            with self.assertRaisesRegex(ValueError,"Total progressive budget"):
                run_progressive(config,mode="visible",profile="fixture",wavelengths=[520],
                    reference_rays=report["reference_loading_rays"],output=Path(tmp)/"blocked",
                    render=render,options=options|{"max_primary_samples":79})
            self.assertEqual(len(calls),2)
