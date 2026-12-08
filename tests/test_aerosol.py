import math
import tempfile
import unittest
from pathlib import Path
from dustphysics.aerosol import export_optics, mass_optics
from dustphysics.coupling import MaterialSample, bulk_optics_from_counts


class AerosolTests(unittest.TestCase):
    def test_mass_normalization_and_existing_bulk_solver_parity(self):
        counts = {1e-6: 3, 2e-6: 1}
        samples = (MaterialSample(5e-7, 1.5, 0.01), MaterialSample(1e-6, 1.5, 0.01))
        density = 2500
        rows, volume, radius = mass_optics(counts, density, samples)
        bulk = bulk_optics_from_counts(counts, 1.0, samples)
        mass = density * sum(n * math.pi * d**3 / 6 for d, n in counts.items())
        for a, b in zip(rows, bulk):
            self.assertAlmostEqual(a.absorption_m2_kg, b.absorption_m_inv / mass, places=9)
            self.assertAlmostEqual(a.scattering_m2_kg, b.scattering_m_inv / mass, places=9)
            self.assertTrue(-1 <= a.asymmetry <= 1)
        scaled, _, _ = mass_optics({d: n * 10 for d, n in counts.items()}, density, samples)
        self.assertEqual(rows, scaled)
        self.assertGreater(volume, 0)
        self.assertTrue(0.5e-6 < radius < 1e-6)

    def test_export_and_invalid_population(self):
        samples = (MaterialSample(5e-7, 1.5, 0), MaterialSample(1e-6, 1.5, 0))
        with self.assertRaises(ValueError):
            mass_optics({1e-6: 0}, 2500, samples)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "optics.json"
            args = dict(counts={1e-6: 1}, density_kg_m3=2500, spectrum=samples,
                        material_sha256="a"*64, material_reference="synthetic test")
            result = export_optics(path, **args)
            self.assertEqual(result["schema"], "dustphysics.aerosol-optics.v1")
            self.assertEqual(len(result["spectral"]), 2)
            with self.assertRaises(FileExistsError):
                export_optics(path, **args)


    def test_population_and_spectral_budget(self):
        from dustphysics.aerosol import MAX_POPULATION_BINS,MAX_SPECTRAL_NODES
        sample=MaterialSample(550e-9,1.5,0.)
        with self.assertRaises(ValueError):
            mass_optics({float(i+1):1 for i in range(MAX_POPULATION_BINS+1)},2500,[sample])
        with self.assertRaises(ValueError):
            mass_optics({1e-6:1},2500,(sample for _ in range(MAX_SPECTRAL_NODES+1)))
        rows,_,_=mass_optics({1e-6:1},2500,[sample])
        self.assertEqual(len(rows),1)
