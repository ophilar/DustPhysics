import json
from pathlib import Path
import unittest
from benchmarks.vehicle_imaging import acquisition_profile


class CloudConvergenceProfileTests(unittest.TestCase):
    def test_refinements_preserve_physical_controls(self):
        base=json.loads((Path(__file__).resolve().parents[1]/"benchmarks/vehicle-sightlines.json").read_text())
        for mode in ("visible","thermal"):
            reference,control=acquisition_profile(base,mode,"cloud_diffuse_holdout")
            for axis in ("grid","film","phase","spp"):
                resolved,refined=acquisition_profile(base,mode,"cloud_diffuse_"+axis)
                for key in ("loading_selection","diffuse_illuminations","tracking","objective","radiation_component"):
                    self.assertEqual(refined[key],control[key])
                self.assertEqual(resolved["imaging"][mode]["seeds"],reference["imaging"][mode]["seeds"])
                self.assertEqual(resolved["views"],reference["views"])
                self.assertEqual(resolved["imaging"]["reference_optical_depths"],reference["imaging"]["reference_optical_depths"])
                self.assertEqual(resolved["imaging"]["loading_reference_view"],reference["imaging"]["loading_reference_view"])
                if axis=="grid":
                    self.assertEqual(resolved["grid"]["spacing_m"],[h/2 for h in reference["grid"]["spacing_m"]])
                elif axis=="film":
                    self.assertEqual(resolved["imaging"]["film_width"],2*reference["imaging"]["film_width"])
                elif axis=="phase":
                    self.assertLess(resolved["imaging"]["phase"]["tolerance"],reference["imaging"]["phase"]["tolerance"])
                else:
                    self.assertGreater(resolved["imaging"][mode]["spp"],reference["imaging"][mode]["spp"])

    def test_mixed_profiles_preserve_parent_and_physical_units(self):
        base=json.loads((Path(__file__).resolve().parents[1]/"benchmarks/vehicle-sightlines.json").read_text())
        for mode in ("visible","thermal"):
            resolved,controls=acquisition_profile(base,mode,"cloud_mixed_grid")
            parent=resolved["imaging"]["profiles"]["cloud_diffuse_dense"]
            lights=controls["diffuse_illuminations"][mode]
            self.assertEqual([s["direct_to_sky_irradiance"] for s in lights],[.1,1.,10.])
            self.assertEqual(len({s["name"] for s in lights}),3)
            sky=parent["diffuse_illuminations"][mode][1]
            for light in lights:
                self.assertEqual({k:light[k] for k in sky if k!="name"},
                                 {k:v for k,v in sky.items() if k!="name"})
            self.assertEqual(parent["diffuse_illuminations"],base["imaging"]["profiles"]["cloud_diffuse_dense"]["diffuse_illuminations"])
            self.assertEqual(controls["grid_refinement"],2)
            self.assertEqual(controls["loading_selection"],[3,10])
            _,fine=acquisition_profile(base,mode,"cloud_diffuse_grid4")
            self.assertEqual(fine["grid_refinement"],4)
            self.assertEqual(fine["loading_selection"],[10])

    def test_fine_physical_camera_controls_change_one_axis(self):
        base=json.loads((Path(__file__).resolve().parents[1]/"benchmarks/vehicle-sightlines.json").read_text())
        for mode in ("visible","thermal"):
            reference,control=acquisition_profile(base,mode,"cloud_diffuse_physical_grid4")
            for axis in ("film","spp"):
                resolved,refined=acquisition_profile(base,mode,"cloud_diffuse_physical_grid4_"+axis)
                self.assertEqual(resolved["grid"],reference["grid"])
                self.assertEqual(resolved["views"],reference["views"])
                self.assertEqual(refined["loading_selection"],[None])
                self.assertEqual(resolved["imaging"][mode]["seeds"],reference["imaging"][mode]["seeds"])
                for key in ("diffuse_illuminations","tracking","objective","radiation_component"):
                    self.assertEqual(refined[key],control[key])
                self.assertEqual(resolved["imaging"]["film_width"],reference["imaging"]["film_width"]*(2 if axis=="film" else 1))
                self.assertEqual(resolved["imaging"][mode]["spp"],reference["imaging"][mode]["spp"]*(2 if axis=="spp" else 1))
