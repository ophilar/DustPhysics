import json
from copy import deepcopy
from pathlib import Path
import unittest
from benchmarks.foam_replay_plan import particle_matrix, spectral_matrix, profile_controls, admit_broad_population

ROOT=Path(__file__).resolve().parents[1]
REPLAY=json.loads((ROOT/"benchmarks/foam_replay_config.json").read_text())
SCENE=json.loads((ROOT/"benchmarks/vehicle-sightlines.json").read_text())


class ReplayPlanTests(unittest.TestCase):
    def test_experiment_sizes_and_explicit_sources(self):
        self.assertEqual([len(particle_matrix(REPLAY,SCENE,k,source_run_id=123,
                          reference_run_id=456 if k in ("full","parcel") else None)["include"])
                          for k in ("full","parcel","native","manual")],[16,12,12,6])
        with self.assertRaises(ValueError):
            particle_matrix(REPLAY,SCENE,"manual",source_run_id=None)
        with self.assertRaises(ValueError):
            particle_matrix(REPLAY,SCENE,"parcel",source_run_id=123)
        with self.assertRaises(ValueError):
            particle_matrix(REPLAY,SCENE,"parcel",source_run_id=123,reference_run_id=123)

    def test_full_regenerates_all_broadband_reference_bands(self):
        rows=particle_matrix(REPLAY,SCENE,"full",source_run_id=123,reference_run_id=456)["include"]
        names=[f"particle-optical-evidence-{r['mode']}-{r['wavelength_nm']}-{r['profile']}-run{r['source_run_id']}"
               for r in rows]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertEqual(len(matrix["include"]),4)
        self.assertEqual(len(diagnostics),12)
        self.assertEqual({r["profile"] for r in matrix["include"]},{"cloud_screen","cloud_dense"})

    def test_suffixed_artifacts_are_separated(self):
        names=[f"particle-optical-evidence-visible-{wave}-cloud_diffuse_dense-t1-run123"
               for wave in (470,520,660)]
        names.append("particle-optical-evidence-visible-520-cloud_diffuse_grid4-run456")
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertEqual(matrix["include"],[{"mode":"visible","profile":"cloud_diffuse_dense",
                                              "suffix":"-t1-run123"}])
        self.assertEqual(diagnostics[0]["missing"],[470,660])
        with self.assertRaises(ValueError):
            spectral_matrix(names[:2],SCENE,REPLAY)

    def test_duplicate_and_unrecognized_cloud_artifacts_fail(self):
        name="particle-optical-evidence-visible-520-cloud_diffuse_grid4-run123"
        for names in ([name,name],[name+"-unexpected"]):
            with self.assertRaises(ValueError):
                spectral_matrix(names,SCENE,REPLAY)

    def test_broad_admission_only(self):
        rows=particle_matrix(REPLAY,SCENE,"broad",source_run_id=123)["include"]
        self.assertEqual(len(rows),3)
        self.assertEqual({(r["mode"],r["profile"]) for r in rows},
                         {("visible","cloud_broad_dense"),("thermal","cloud_broad_dense"),
                          ("visible","cloud_broad_ground_solar")})
        names=[f"particle-optical-evidence-{r['mode']}-{r['wavelength_nm']}-{r['profile']}" for r in rows]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertFalse(matrix["include"])
        self.assertEqual(len(diagnostics),3)

    def test_broad_spectral_matrix_uses_dense_grid(self):
        rows=particle_matrix(REPLAY,SCENE,"broad_spectral",source_run_id=123)["include"]
        self.assertEqual(len(rows),3)
        self.assertTrue(all(r["wavelength_nm"]=="all" for r in rows))
        profile="cloud_broad_ground_solar"
        names=[f"particle-optical-evidence-visible-{w}-{profile}" for w in range(400,701,10)]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertEqual(len(matrix["include"]),1)
        self.assertFalse(diagnostics)
        matrix,diagnostics=spectral_matrix(names[:-1],SCENE,REPLAY)
        self.assertFalse(matrix["include"])
        self.assertEqual(diagnostics[0]["missing"],[700])
        matrix,diagnostics=spectral_matrix([f"particle-optical-evidence-visible-all-{profile}"],SCENE,REPLAY)
        self.assertEqual(len(matrix["include"]),1)
        self.assertFalse(diagnostics)

    def test_independent_solar_refinements(self):
        parent=profile_controls(SCENE,"cloud_broad_ground_solar")
        for profile,axis in (("cloud_broad_ground_solar_grid2","grid_refinement"),
                             ("cloud_broad_ground_solar_spp4","spp")):
            child=profile_controls(SCENE,profile)
            self.assertEqual({k for k in child if child[k]!=parent.get(k)},{"wavelength_nm",axis})
    def test_broad_population_phase_resources(self):
        from benchmarks.vehicle_dust import expand_size_distribution
        source=json.loads((ROOT/"benchmarks/vehicle-dust-source-broad.json").read_text())
        for bins in (6,16):
            scene=deepcopy(SCENE)
            expanded=expand_size_distribution(source,bins_per_band=bins)
            profile="cloud_broad_ground_solar_grid2"
            self.assertEqual(admit_broad_population(scene,profile,expanded),bins*4)
            limits=profile_controls(scene,profile)["phase_overrides"]
            self.assertEqual(limits["max_components"],bins*4)
            self.assertEqual(limits["max_weight_bytes"],(bins*4-1)*160*20*16*4)
            self.assertGreaterEqual(limits["max_table_values"],bins*4*65537*16)
        with self.assertRaises(ValueError):
            admit_broad_population(deepcopy(SCENE),profile,expand_size_distribution(source,bins_per_band=8))
