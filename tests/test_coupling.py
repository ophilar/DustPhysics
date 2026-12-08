import tempfile
import unittest
from math import pi
from pathlib import Path
from dustphysics.coupling import Parcel, MaterialSample, read_foam_cloud, bulk_optics
from dustphysics.scattering import SphereCase, mie_sphere

# Exact legacy ASCII layout emitted by OpenFOAM's lagrangianWriter.
CLOUD = """# vtk DataFile Version 2.0
parcel export format fixture
ASCII
DATASET POLYDATA
POINTS 2 float
0 0 0 1 0 0
VERTICES 2 4
1 0
1 1
POINT_DATA 2
FIELD attributes 3
d 1 2 float
0.000001 0.000002
nParticle 1 2 float
10 20
U 3 2 float
1 2 3 4 5 6
"""

class CouplingTests(unittest.TestCase):
    def test_vtk_parcel_fields_and_weighted_optics(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"cloud.vtk"
            path.write_text(CLOUD)
            parcels = read_foam_cloud(path)
        self.assertEqual(len(parcels), 2)
        self.assertEqual(parcels[1].position_m, (1,0,0))
        self.assertEqual(parcels[0].velocity_m_s, (1,2,3))
        self.assertEqual([p.multiplicity for p in parcels], [10,20])
        self.assertAlmostEqual(parcels[0].diameter_m, 1e-6, places=12)
        sample = MaterialSample(550e-9,1.5,0.01)
        result, = bulk_optics(parcels, 2, [sample])
        expected = 0
        for p in parcels:
            r = p.diameter_m/2
            expected += p.multiplicity*pi*r*r*mie_sphere(SphereCase(r,550e-9,1.5,0.01)).extinction/2
        self.assertAlmostEqual(result.extinction_m_inv/expected, 1)
        self.assertAlmostEqual((result.absorption_m_inv+result.scattering_m_inv)/result.extinction_m_inv, 1)

    def test_missing_weights_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"cloud.vtk"
            path.write_text(CLOUD.replace("nParticle", "unknown"))
            with self.assertRaisesRegex(ValueError, "nParticle"):
                read_foam_cloud(path)

    def test_zero_population_and_spectral_samples(self):
        result = bulk_optics([], 1, [MaterialSample(550e-9,1.5,0), MaterialSample(4e-3,1.5,0)])
        self.assertEqual([r.extinction_m_inv for r in result], [0,0])

    def test_multiplicity_and_volume_scaling(self):
        sample = [MaterialSample(550e-9,1.5,0.01)]
        p = Parcel((0,0,0),(0,0,0),1e-6,10)
        a, = bulk_optics([p], 1, sample)
        b, = bulk_optics([p,p], 2, sample)
        self.assertEqual(a, b)

    def test_parcel_sampling_summary_preserves_volume_across_grids(self):
        from dustphysics.coupling import UniformGrid, cell_parcels, parcel_sampling_summary
        parcels=[Parcel((.1,.1,.1),(0,0,0),1e-6,2),
                 Parcel((.6,.1,.1),(0,0,0),1e-6,6),
                 Parcel((.7,.1,.1),(0,0,0),1e-6,0)]
        coarse=UniformGrid((0,0,0),(1,1,1),(1,1,1))
        fine=UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        a,b=(parcel_sampling_summary(cell_parcels(parcels,g),g) for g in (coarse,fine))
        self.assertEqual((a["occupied_cells"],b["occupied_cells"]),(1,2))
        self.assertEqual((a["singleton_cells"],b["singleton_cells"]),(0,2))
        self.assertEqual(a["nonzero_parcels"],2)
        self.assertEqual(b["nonzero_parcels"],2)
        self.assertAlmostEqual(a["represented_solid_volume_m3"]/b["represented_solid_volume_m3"],1.)
        self.assertEqual(a["solid_volume_fraction_in_singleton_cells"],0.)
        self.assertEqual(b["solid_volume_fraction_in_singleton_cells"],1.)
        self.assertAlmostEqual(a["max_cell_solid_fraction"],8*pi/6*1e-18)
        self.assertAlmostEqual(b["max_cell_solid_fraction"],6*pi/6*1e-18/.125)
        self.assertIsNone(parcel_sampling_summary({},fine)["mean_parcels_per_occupied_cell"])

    def test_inventory_reads_active_and_density_together(self):
        from dustphysics.coupling import read_foam_inventory, read_foam_cloud_with_density
        text=CLOUD.replace("FIELD attributes 3","FIELD attributes 5")+"rho 1 2 float\n2500 2600\nactive 1 2 float\n1 0\n"
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"cloud.vtk"
            path.write_text(text)
            parcels,rhos,flags=read_foam_inventory(path)
            self.assertEqual((rhos,flags),((2500.,2600.),(1.,0.)))
            self.assertEqual(read_foam_cloud_with_density(path,moving_only=True),
                             ((parcels[0],),(rhos[0],)))

    def test_native_declarations_rejected_before_reader(self):
        from dustphysics.coupling import preflight_foam_ascii
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"cloud.vtk"
            for text in (CLOUD.replace("POINTS 2","POINTS 1000000000"),
                         CLOUD.replace("U 3 2 float","U 3 1000000000 float"),
                         CLOUD.replace("VERTICES 2 4","VERTICES 2 1000000000")):
                path.write_text(text)
                with self.assertRaises(ValueError):
                    preflight_foam_ascii(path)

    def test_invalid_volume(self):
        with self.assertRaises(ValueError):
            bulk_optics([],0,[MaterialSample(550e-9,1.5,0)])


class ExactGridPredicateTests(unittest.TestCase):
    def test_boundary_decisions_match_exact_represented_grid(self):
        from fractions import Fraction
        from math import nextafter,inf
        from dustphysics.coupling import UniformGrid
        grid=UniformGrid((0.1,0.,0.),(0.1,1.,1.),(8,1,1))
        for n in range(9):
            boundary=0.1+n*0.1
            for x in (nextafter(boundary,-inf),boundary,nextafter(boundary,inf)):
                expected=(Fraction(x)-Fraction(.1))//Fraction(.1)
                if 0<=expected<8:
                    self.assertEqual(grid.cell((x,.5,.5)),(expected,0,0))
                else:
                    with self.assertRaises(ValueError):
                        grid.cell((x,.5,.5))
