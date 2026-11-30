import tempfile
import unittest
from pathlib import Path
import numpy as np
from dustphysics.dda_geometry import AxisymmetricGeometry,read_mueller,normalized_intensity

class GeometryTests(unittest.TestCase):
    def test_explicit_shapes(self):
        self.assertEqual(AxisymmetricGeometry("ellipsoid",1.5).adda_shape(),("ellipsoid","1","1.5"))
        self.assertEqual(AxisymmetricGeometry("bisphere",1.25).adda_shape(),("bisphere","1.25"))
        with self.assertRaises(ValueError):
            AxisymmetricGeometry("bisphere",.9)

    def test_native_matrix_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"mueller"
            header="theta "+" ".join(f"s{i}{j}" for i in range(1,5) for j in range(1,5))
            rows=[" ".join([str(angle)]+["1"]*16) for angle in (0,90,180)]
            path.write_text(header+"\n"+"\n".join(rows))
            theta,matrix=read_mueller(path)
            mu,intensity=normalized_intensity(theta,matrix)
            np.testing.assert_allclose(intensity,1/(4*np.pi))
            self.assertEqual(matrix.shape,(3,4,4))
            path.write_text(header+"\n"+"\n".join(rows[:-1]))
            with self.assertRaises(ValueError):
                read_mueller(path)
