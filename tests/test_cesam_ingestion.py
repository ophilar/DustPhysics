import unittest
import tempfile
from pathlib import Path
from scripts.source_acquisition import read_bounded_file
from scripts.ingest_cesam_measurements import parse_edf,overlap,MASS_NAMES,ORIGIN


def fixture(kind,times):
    names=tuple(f"abs{i}" for i in range(1,94)) if kind=="ftir" else MASS_NAMES
    header=["EXPERIMENT=Niger dust","NAME_OF_PLATFORM=CESAM",f"UNITS(0)={ORIGIN}","COLUMN 0=TIME"]
    for i,name in enumerate(names,1):
        unit="a.u." if kind=="ftir" else "µm" if i==5 else "µg m-3"
        desc=f"aerosol absorbance from FTIR at {740+8*(i-1)} cm-1" if kind=="ftir" else "fixture"
        header.extend([f"SHORT_NAME({i})={name}",f"COLUMN {i}={name}",f"UNITS({i})={unit}",
                       f"DESCRIPTION({i})={desc}",f"MISSING_VALUE({i})=-9999",f"ACCURACY_REL({i})=1%"])
    header.extend([f"NUMBER OF COLUMNS={len(names)+1}","&&&&"])
    header.extend(" ".join(map(str,[t,*([v]*len(names))])) for t,v in times)
    return "\n".join(header).encode()


class CesamIngestionTests(unittest.TestCase):
    def test_original_units_and_missing_values(self):
        f=parse_edf(fixture("ftir",[(0,-9999),(10,-.01),(20,.1)]),"ftir")
        m=parse_edf(fixture("mass",[(30,1000),(40,2000)]),"mass")
        self.assertEqual(f["missing_values"],93)
        self.assertEqual(f["negative_observations"],93)
        self.assertEqual(f["rows"][1]["values"][0],-.01)
        self.assertAlmostEqual(f["channels"][0]["wavelength_m"],.01/740)
        self.assertAlmostEqual(m["rows"][0]["values"][0],1e-6)
        self.assertAlmostEqual(m["rows"][0]["values"][4],.001)
        self.assertEqual(overlap(f,m)["gap_s"],10)
        self.assertFalse(overlap(f,m)["joint_calibration_permitted"])

    def test_malformed_source_rejected(self):
        with self.assertRaises(ValueError):
            parse_edf(fixture("mass",[(1,1),(1,2)]),"mass")
        with self.assertRaises(ValueError):
            parse_edf(fixture("mass",[(1,-1)]),"mass")
        with self.assertRaises(ValueError):
            parse_edf(fixture("ftir",[(1,.1)]).replace(b"740 cm-1",b"741 cm-1"),"ftir")

    def test_overlapping_ranges_not_proof_of_alignment(self):
        f=parse_edf(fixture("ftir",[(1,.1),(3,.1)]),"ftir")
        m=parse_edf(fixture("mass",[(2,1),(4,1)]),"mass")
        self.assertEqual(overlap(f,m)["overlap_s"],[2,3])
        self.assertFalse(overlap(f,m)["joint_calibration_permitted"])

    def test_local_ingestion_file_bound(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory)/"measurement"
            source.write_bytes(b"1234")
            self.assertEqual(read_bounded_file(source, max_bytes=4), b"1234")
            with self.assertRaisesRegex(ValueError, "budget"):
                read_bounded_file(source, max_bytes=3)
