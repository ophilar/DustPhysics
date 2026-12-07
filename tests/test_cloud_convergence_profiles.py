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
