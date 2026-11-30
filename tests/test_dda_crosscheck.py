import json
import tempfile
import unittest
from pathlib import Path
from benchmarks.dda_crosscheck import read_efficiencies
from dustphysics.scattering import Efficiencies

class DdaCrosscheckTests(unittest.TestCase):
    def test_upstream_result_contract(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"results.json"
            path.write_text(json.dumps({"case":"sphere","engines":{
                "adda":{"Qext":0.5,"Qabs":0.125},
                "ddscat":{"Qext":0.5,"Qabs":0.125}}}))
            self.assertEqual(read_efficiencies(path),
                             {"adda":Efficiencies(0.5,0.125,0.375),
                              "ddscat":Efficiencies(0.5,0.125,0.375)})

    def test_missing_solver_or_quantity_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"results.json"
            path.write_text(json.dumps({"engines":{"adda":{"Qext":0.5,"Qabs":0.125}}}))
            with self.assertRaises(ValueError):
                read_efficiencies(path)
            path.write_text(json.dumps({"engines":{"adda":{},"ddscat":{}}}))
            with self.assertRaises(KeyError):
                read_efficiencies(path)
