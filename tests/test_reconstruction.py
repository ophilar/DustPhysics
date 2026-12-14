import unittest
from math import fsum
from types import SimpleNamespace

from dustphysics.reconstruction import tent_cell_weights, tent_integral


def grid(spacing):
    return SimpleNamespace(origin_m=(0.,)*3, spacing_m=(spacing,)*3,
                           shape=(round(4/spacing),)*3)


class TentTests(unittest.TestCase):
    def test_exact_integrals(self):
        for a, b, expected in [(-2, 2, 1.), (-1, 0, .5), (0, 1, .5),
                               (-.5, .5, .75), (1, 2, 0.), (0, .5, .375)]:
            self.assertAlmostEqual(tent_integral(a, b), expected)

    def test_symmetric_known_cell_weights(self):
        weights = tent_cell_weights((2.,)*3, grid(1.), (1.,)*3, max_cells=8)
        self.assertEqual(len(weights), 8)
        self.assertEqual(set(weights.values()), {.125})

    def test_refinement_commutes_with_aggregation(self):
        position, bandwidth = (1.83, 2.17, 2.06), (.61, .43, .72)
        coarse = tent_cell_weights(position, grid(.5), bandwidth, max_cells=10000)
        for spacing in (.25, .125, .0625):
            fine = tent_cell_weights(position, grid(spacing), bandwidth, max_cells=100000)
            ratio = round(.5/spacing)
            groups = {}
            for cell, weight in fine.items():
                groups.setdefault(tuple(i//ratio for i in cell), []).append(weight)
            self.assertEqual(set(groups), set(coarse))
            for cell, weight in coarse.items():
                self.assertAlmostEqual(fsum(groups[cell]), weight, places=14)
            self.assertAlmostEqual(fsum(fine.values()), 1., places=14)

    def test_boundary_and_budget_rejections(self):
        with self.assertRaisesRegex(ValueError, "boundary"):
            tent_cell_weights((.1, 2., 2.), grid(.25), (.2,)*3, max_cells=100)
        with self.assertRaisesRegex(ValueError, "budget"):
            tent_cell_weights((2.,)*3, grid(.0625), (1.,)*3, max_cells=100)
        with self.assertRaisesRegex(ValueError, "bandwidth"):
            tent_cell_weights((2.,)*3, grid(.25), (0.,)*3, max_cells=100)

    def test_population_conserves_each_size(self):
        from dustphysics.reconstruction import reconstruct_counts
        parcels = [SimpleNamespace(position_m=(1.83, 2.17, 2.06),
                   diameter_m=d, multiplicity=n) for d, n in
                   [(1e-6, 10.), (2e-6, 90.), (1e-6, 20.)]]
        widths = lambda p: (.25,)*3 if p.diameter_m == 1e-6 else (.5,)*3
        for spacing in (.5, .25, .125, .0625):
            counts, used = reconstruct_counts(parcels, grid(spacing), bandwidth=widths,
                admit_support=lambda p, h: True, max_parcels=3, max_contributions=100000)
            self.assertGreaterEqual(used, len(counts))
            for d, expected in [(1e-6, 30.), (2e-6, 90.)]:
                actual = fsum(row.get(d, 0.) for row in counts.values())
                self.assertAlmostEqual(actual/expected, 1., places=14)
        with self.assertRaisesRegex(ValueError, "fluid geometry"):
            reconstruct_counts(parcels, grid(.5), bandwidth=widths,
                admit_support=lambda p, h: False, max_parcels=3, max_contributions=100000)
        with self.assertRaisesRegex(ValueError, "budget"):
            reconstruct_counts(parcels, grid(.5), bandwidth=widths,
                admit_support=lambda p, h: True, max_parcels=3, max_contributions=1)
