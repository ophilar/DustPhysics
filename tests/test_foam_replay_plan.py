import json
from copy import deepcopy
from pathlib import Path
import unittest
from benchmarks.foam_replay_plan import vehicle_matrix, spectral_matrix, profile_controls

ROOT=Path(__file__).resolve().parents[1]
REPLAY=json.loads((ROOT/"benchmarks/foam_replay_config.json").read_text())
SCENE=json.loads((ROOT/"benchmarks/vehicle-sightlines.json").read_text())


class ReplayPlanTests(unittest.TestCase):
    def test_experiment_sizes(self):
        self.assertEqual([len(vehicle_matrix(REPLAY,SCENE,k)["include"])
                          for k in ("push","full","parcel","wake","manual")],[2,16,12,12,6])

    def test_full_regenerates_all_broadband_reference_bands(self):
        rows=vehicle_matrix(REPLAY,SCENE,"full")["include"]
        names=[f"vehicle-optical-replay-evidence-{r['mode']}-{r['wavelength_nm']}-{r['profile']}-run{r['source_run_id']}"
               for r in rows]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertEqual(len(matrix["include"]),4)
        self.assertEqual(len(diagnostics),12)
        self.assertEqual({r["profile"] for r in matrix["include"]},{"cloud_screen","cloud_dense"})

    def test_push_smoke_preserves_both_bands(self):
        historical=deepcopy(REPLAY)
        historical["vehicle_replay"].pop("broad_refinement_run_id",None)
        rows=vehicle_matrix(historical,SCENE,"push")["include"]
        names=[f"vehicle-optical-replay-evidence-{r['mode']}-{r['wavelength_nm']}-{r['profile']}-run{r['source_run_id']}" for r in rows]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertEqual(len(matrix["include"]),2)
        self.assertEqual(len(diagnostics),2)
        self.assertEqual({r["profile"] for r in matrix["include"]},{"cloud_screen"})
        self.assertEqual({r["mode"] for r in matrix["include"]},{"visible","thermal"})

    def test_suffixed_artifacts_are_separated(self):
        names=[f"vehicle-optical-replay-evidence-visible-{wave}-cloud_diffuse_dense-t1-run123"
               for wave in (470,520,660)]
        names.append("vehicle-optical-replay-evidence-visible-520-cloud_diffuse_grid4-run456")
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertEqual(matrix["include"],[{"mode":"visible","profile":"cloud_diffuse_dense",
                                              "suffix":"-t1-run123"}])
        self.assertEqual(diagnostics[0]["missing"],[470,660])
        with self.assertRaises(ValueError):
            spectral_matrix(names[:2],SCENE,REPLAY)

    def test_duplicate_and_unrecognized_cloud_artifacts_fail(self):
        name="vehicle-optical-replay-evidence-visible-520-cloud_diffuse_grid4-run123"
        for names in ([name,name],[name+"-unexpected"]):
            with self.assertRaises(ValueError):
                spectral_matrix(names,SCENE,REPLAY)

    def test_broad_admission_only(self):
        rows=vehicle_matrix(REPLAY,SCENE,"broad")["include"]
        self.assertEqual(len(rows),3)
        self.assertEqual({(r["mode"],r["profile"]) for r in rows},
                         {("visible","cloud_broad_dense"),("thermal","cloud_broad_dense"),
                          ("visible","cloud_broad_ground_solar")})
        names=[f"vehicle-optical-replay-evidence-{r['mode']}-{r['wavelength_nm']}-{r['profile']}" for r in rows]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertFalse(matrix["include"])
        self.assertEqual(len(diagnostics),3)

    def test_broad_spectral_matrix_uses_dense_grid(self):
        rows=vehicle_matrix(REPLAY,SCENE,"broad_spectral")["include"]
        self.assertEqual(len(rows),3)
        self.assertTrue(all(r["wavelength_nm"]=="all" for r in rows))
        profile="cloud_broad_ground_solar"
        names=[f"vehicle-optical-replay-evidence-visible-{w}-{profile}" for w in range(400,701,10)]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertEqual(len(matrix["include"]),1)
        self.assertFalse(diagnostics)
        matrix,diagnostics=spectral_matrix(names[:-1],SCENE,REPLAY)
        self.assertFalse(matrix["include"])
        self.assertEqual(diagnostics[0]["missing"],[700])
        matrix,diagnostics=spectral_matrix([f"vehicle-optical-replay-evidence-visible-all-{profile}"],SCENE,REPLAY)
        self.assertEqual(len(matrix["include"]),1)
        self.assertFalse(diagnostics)

    def test_push_launches_independent_solar_refinements(self):
        rows=vehicle_matrix(REPLAY,SCENE,"push")["include"]
        self.assertEqual(len(rows),2)
        self.assertEqual({r["profile"] for r in rows},
                         {"cloud_broad_ground_solar_grid2","cloud_broad_ground_solar_spp4"})
        self.assertTrue(all(r["wavelength_nm"]==520 and r["mode"]=="visible"
                            and r["source_run_id"]==REPLAY["vehicle_replay"]["broad_refinement_run_id"]
                            for r in rows))
        parent=profile_controls(SCENE,"cloud_broad_ground_solar")
        for row in rows:
            child=profile_controls(SCENE,row["profile"])
            self.assertTrue(child["ground_solar"])
            self.assertEqual(child["phase_overrides"],parent["phase_overrides"])
            self.assertEqual(child["loading_selection"],parent["loading_selection"])
            changed={key for key in child if child[key]!=parent.get(key)}
            self.assertEqual(changed,{"wavelength_nm","grid_refinement"} if row["profile"].endswith("grid2") else {"wavelength_nm","spp"})
        names=[f"vehicle-optical-replay-evidence-visible-520-{r['profile']}-run{r['source_run_id']}" for r in rows]
        matrix,diagnostics=spectral_matrix(names,SCENE,REPLAY)
        self.assertFalse(matrix["include"])
        self.assertEqual(len(diagnostics),2)
        invalid=deepcopy(REPLAY)
        invalid["vehicle_replay"]["broad_refinement_run_id"]=0
        with self.assertRaises(ValueError):
            vehicle_matrix(invalid,SCENE,"push")
