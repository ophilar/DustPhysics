import unittest
from math import fsum

from dustphysics.coupling import BulkOptics, MaterialSample, UniformGrid, bulk_optics_from_counts, hierarchical_optics
from dustphysics.transport import direct_spectral_sightline


class HierarchicalOpticsTests(unittest.TestCase):
    def setUp(self):
        self.grid = UniformGrid((0.,)*3, (.5,)*3, (4,)*3)
        self.wavelength = 550e-9

    def test_integrated_optical_coefficients_preserve_population(self):
        leaves = {(1,(0,0,0)): {1e-6: 8., 2e-6: 16.},
                  (0,(2,0,0)): {1e-6: 3.}}
        spectrum = (MaterialSample(self.wavelength, 1.5, .01),
                    MaterialSample(10e-6, 1.6, .02))
        cells = hierarchical_optics(leaves, self.grid, spectrum)
        whole = bulk_optics_from_counts({1e-6:11., 2e-6:16.}, 1., spectrum)
        for i, target in enumerate(whole):
            for key in ("extinction_m_inv", "absorption_m_inv", "scattering_m_inv"):
                value = fsum(getattr(rows[i],key)*self.grid.cell_volume_m3*8**level
                             for (level,_),rows in cells.items())
                self.assertAlmostEqual(value/getattr(target,key), 1., places=13)
        with self.assertRaisesRegex(ValueError, "Overlapping"):
            hierarchical_optics({**leaves,(0,(0,0,0)):{1e-6:1.}}, self.grid, spectrum)

    def test_hierarchical_sightline_equals_uniform_expansion(self):
        w = self.wavelength
        coarse = (BulkOptics(w,3.,1.,2.),)
        fine = (BulkOptics(w,2.,1.,1.),)
        leaves = {(1,(0,1,0)): coarse, (1,(0,0,0)): fine,
                  (0,(2,2,0)): fine, (0,(3,2,0)): fine}
        expanded = {}
        for (level, cell), rows in leaves.items():
            scale = 2**level
            for i in range(cell[0]*scale,(cell[0]+1)*scale):
                for j in range(cell[1]*scale,(cell[1]+1)*scale):
                    for k in range(cell[2]*scale,(cell[2]+1)*scale):
                        expanded[i,j,k] = rows
        for start,end in [((0.,1.,.25),(2.,1.,.25)), ((2.,1.,.25),(0.,1.,.25))]:
            opts = dict(first_interaction=True)
            actual = direct_spectral_sightline(self.grid,leaves,[w],start,end,hierarchical=True,**opts)
            expected = direct_spectral_sightline(self.grid,expanded,[w],start,end,**opts)
            self.assertEqual(actual["crossed_cells"],3)
            self.assertAlmostEqual(actual["occupied_path_m"],2.)
            self.assertAlmostEqual(actual["spectrum"][0]["optical_depth"],5.)
            for key,value in expected["spectrum"][0].items():
                self.assertAlmostEqual(actual["spectrum"][0][key],value,places=13)
        with self.assertRaisesRegex(ValueError,"Overlapping"):
            direct_spectral_sightline(self.grid,{**leaves,(0,(0,2,0)):fine},[w],
                                     (0.,1.,.25),(2.,1.,.25),hierarchical=True)

    def test_empty_hierarchy_uses_domain_contract(self):
        result = direct_spectral_sightline(self.grid,{},[self.wavelength],
                                           (0.,.25,.25),(2.,.25,.25),hierarchical=True)
        self.assertEqual(result["spectrum"][0]["direct_transmittance"],1.)
        with self.assertRaisesRegex(ValueError,"domain"):
            direct_spectral_sightline(self.grid,{},[self.wavelength],
                                      (-1.,.25,.25),(2.,.25,.25),hierarchical=True)
