import json
import re
import tempfile
import unittest
from pathlib import Path
from benchmarks.dda_crosscheck import read_efficiencies, configure_ddscat, require_completed_ddscat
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

    def test_qtable_config_uses_final_averaged_coefficients(self):
        config = {"outputs":{},"extra_files":["ddscat.log_000"]}
        configure_ddscat(config)
        table = "   aeff       wave       Q_ext     Q_abs      Q_sca     g(1)=<cos>  <cos^2>    Q_bk       Nsca\n  1.0000E-01  5.0000E-01  4.3040E-01  2.7060E-01  1.5980E-01  0 0 0 100\n"
        for name, expected in (("Qext",.4304),("Qabs",.2706)):
            self.assertEqual(float(re.search(config["outputs"][name]["pattern"],table).group("value")),expected)

    def test_native_abort_is_rejected_even_with_wrapper_success(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            native = root/"results/sphere/ddscat"
            native.mkdir(parents=True)
            log = native/"stdout_01.txt"
            log.write_text("FATAL ERROR IN PROCEDURE: pimqmrcg")
            with self.assertRaisesRegex(RuntimeError,"aborted"):
                require_completed_ddscat(root)
            log.write_text("finished")
            with self.assertRaisesRegex(RuntimeError,"averaged"):
                require_completed_ddscat(root)
            (native/"w000r000.avg").touch()
            require_completed_ddscat(root)
