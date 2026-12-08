import json
import unittest
from math import pi, cos, radians
from pathlib import Path
from dustphysics.solar import ground_spectral_illumination


class GroundSolarTests(unittest.TestCase):
    def test_reference_reconstructs_tilted_global(self):
        root=Path(__file__).resolve().parents[1]
        ref=json.loads((root/"reference/data/astm-g173-visible.json").read_text())
        nodes=[400,520,700]
        for albedo in (0.,.2):
            results=ground_spectral_illumination(ref,nodes,ground_albedo=albedo)
            tilt=radians(ref["plane_tilt_deg"])
            zen=radians(ref["solar_zenith_deg"])
            for node,row in zip(nodes,results,strict=True):
                expected=next(r[2] for r in ref["rows"] if r[0]==node)
                reconstructed=(row["direct_irradiance"]*cos(zen-tilt)
                    + pi*row["sky_radiance"]*(1+cos(tilt))/2
                    + pi*row["ground_radiance"]*(1-cos(tilt))/2)/1e9
                self.assertAlmostEqual(reconstructed,expected,places=12)
        for nodes in ([399,400],[400,701],[520,400]):
            with self.assertRaises(ValueError):
                ground_spectral_illumination(ref,nodes,ground_albedo=.2)
