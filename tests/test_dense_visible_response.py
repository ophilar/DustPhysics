import json
import unittest
from pathlib import Path
from benchmarks.foam_pulse_optics import shortwave_samples

ROOT=Path(__file__).resolve().parents[1]


class VisibleResponseTests(unittest.TestCase):
    def test_dense_camera_grid_and_material_support(self):
        response=json.loads((ROOT/"reference/data/nikon-d5100-response.json").read_text())
        short=json.loads((ROOT/"reference/data/di-biagio-2019-table4.json").read_text())
        nodes=response["wavelengths_nm"]
        self.assertEqual(nodes,list(range(400,701,5)))
        samples=shortwave_samples(short,nodes)
        self.assertEqual(len(samples),61)
        row=next(r for r in short["samples"] if r["name"]=="Niger")
        i=short["wavelengths_nm"].index(520)
        self.assertEqual(samples[nodes.index(520)].k,row["k"][i])
        self.assertEqual(max(range(len(nodes)),key=lambda i:response["response"][i][0]),nodes.index(595))
        for unsupported in ([369,400],[400,951],[520,510]):
            with self.assertRaises(ValueError):
                shortwave_samples(short,unsupported)
