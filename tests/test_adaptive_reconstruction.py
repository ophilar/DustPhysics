import unittest
from math import fsum
from types import SimpleNamespace

from dustphysics.reconstruction import adaptive_cells, neighbor_bandwidths, reconstruct_counts


def parcel(x, d=1e-6, n=1.):
    return SimpleNamespace(position_m=(x, 2., 2.), diameter_m=d, multiplicity=n)


def grid():
    return SimpleNamespace(origin_m=(0.,)*3, spacing_m=(.5,)*3, shape=(8,)*3)


class AdaptiveTests(unittest.TestCase):
    def test_neighbor_widths_distinguish_dense_and_sparse_and_preserve_sizes(self):
        parcels = [parcel(x) for x in (1., 1.1, 1.2, 2.5, 3.1)]
        parcels.extend(parcel(x, 2e-6, 10.) for x in (1.4, 1.8, 2.2))
        widths = neighbor_bandwidths(parcels, neighbors=1, min_width_m=.05,
                                     max_width_m=.8, max_parcels=8)
        self.assertAlmostEqual(widths[1e-6, parcels[0].position_m][0], .1)
        self.assertAlmostEqual(widths[1e-6, parcels[3].position_m][0], .6)
        self.assertAlmostEqual(widths[2e-6, parcels[5].position_m][0], .4)
        counts, _ = reconstruct_counts(parcels, grid(),
            bandwidth=lambda p: widths[p.diameter_m, p.position_m],
            admit_support=lambda p, h: True, max_parcels=8, max_contributions=10000)
        for d, target in [(1e-6, 5.), (2e-6, 30.)]:
            self.assertAlmostEqual(fsum(row.get(d, 0.) for row in counts.values()), target)

    def test_neighbor_support_and_budgets_reject(self):
        p = [parcel(1.), parcel(2.)]
        for changes in ({'neighbors': 2}, {'max_width_m': .5}, {'max_parcels': 1}):
            opts = dict(neighbors=1, min_width_m=.1, max_width_m=2., max_parcels=2)
            with self.assertRaises(ValueError):
                neighbor_bandwidths(p, **(opts | changes))

    def test_exact_uniform_block_merges(self):
        counts = {(i,j,k): {1e-6: 2., 2e-6: 3.}
                  for i in range(4) for j in range(4) for k in range(4)}
        leaves, bound = adaptive_cells(counts, grid(), max_level=2,
                            relative_volume_l1=0., admit_cell=lambda level, cell: True)
        self.assertEqual(leaves, {(2,(0,0,0)): {1e-6: 128., 2e-6: 192.}})
        self.assertEqual(bound, 0.)

    def test_sparse_bound_against_independent_expansion(self):
        counts = {(0,0,0): {1e-6: 2., 2e-6: 3.}, (1,0,0): {1e-6: 6.},
                  (4,4,4): {2e-6: 20.}, (7,7,7): {1e-6: 100.}}
        for tolerance in (0., .2, 1., 2.):
            leaves, bound = adaptive_cells(counts, grid(), max_level=3,
                relative_volume_l1=tolerance, admit_cell=lambda level, cell: True)
            expanded = {}
            for (level, cell), row in leaves.items():
                scale = 2**level
                for i in range(cell[0]*scale,(cell[0]+1)*scale):
                    for j in range(cell[1]*scale,(cell[1]+1)*scale):
                        for k in range(cell[2]*scale,(cell[2]+1)*scale):
                            self.assertNotIn((i,j,k), expanded)
                            expanded[i,j,k] = {d: v/scale**3 for d,v in row.items()}
            for d in (1e-6, 2e-6):
                self.assertAlmostEqual(fsum(row.get(d,0.) for row in counts.values()),
                                       fsum(row.get(d,0.) for row in expanded.values()))
            total = fsum(v*d**3 for row in counts.values() for d,v in row.items())
            error = fsum(d**3*abs(counts.get(c,{}).get(d,0.)-expanded.get(c,{}).get(d,0.))
                         for c in counts.keys() | expanded.keys() for d in (1e-6,2e-6))/total
            self.assertLessEqual(error, bound+1e-14)
            self.assertLessEqual(bound, tolerance+1e-14)

    def test_geometry_forbids_merges(self):
        counts = {(0,0,0): {1e-6: 2.}}
        leaves, bound = adaptive_cells(counts, grid(), max_level=3,
            relative_volume_l1=2., admit_cell=lambda level, cell: level == 0)
        self.assertEqual(leaves, {(0,(0,0,0)): counts[0,0,0]})
        self.assertEqual(bound, 0.)
        with self.assertRaisesRegex(ValueError, 'fluid geometry'):
            adaptive_cells(counts, grid(), max_level=1, relative_volume_l1=2.,
                           admit_cell=lambda level, cell: False)

    def test_compensated_reconstruction_matches_independent_fsum(self):
        from dustphysics.reconstruction import tent_cell_weights
        p = [parcel(1.83, n=n) for n in [1e16, 1., 1e-12, 2., 5e15]*100]
        expected = {}
        for item in p:
            for cell, weight in tent_cell_weights(item.position_m, grid(), (.3,)*3,
                                                  max_cells=100).items():
                expected.setdefault(cell, []).append(item.multiplicity*weight)
        counts, used = reconstruct_counts(p, grid(), bandwidth=lambda p: (.3,)*3,
            admit_support=lambda p, h: True, max_parcels=len(p), max_contributions=10000)
        self.assertEqual(used, sum(map(len, expected.values())))
        self.assertEqual(counts, {cell: {1e-6: fsum(values)} for cell, values in expected.items()})

    def test_direct_hierarchy_against_fine_reference(self):
        from dustphysics.reconstruction import direct_hierarchy
        p = [parcel(1.83, n=7.), parcel(2.1, 2e-6, 5.), parcel(2.55, n=19.)]
        opts = dict(bandwidth=lambda p: (.7, .5, .6), admit_support=lambda p,h: True,
                    max_parcels=len(p), max_contributions=100000)
        counts, _ = reconstruct_counts(p, grid(), **opts)
        for tolerance in (0., .2, 1., 2.):
            leaves, bound, work = direct_hierarchy(p, grid(), **opts, max_level=3,
                relative_volume_l1=tolerance, admit_cell=lambda level, cell: True)
            expanded = {}
            for (level, cell), row in leaves.items():
                scale = 2**level
                for i in range(cell[0]*scale,(cell[0]+1)*scale):
                    for j in range(cell[1]*scale,(cell[1]+1)*scale):
                        for k in range(cell[2]*scale,(cell[2]+1)*scale):
                            self.assertNotIn((i,j,k), expanded)
                            expanded[i,j,k] = {d: v/scale**3 for d,v in row.items()}
            total = fsum(d**3*v for row in counts.values() for d,v in row.items())
            error = fsum(d**3*abs(counts.get(c,{}).get(d,0.)-expanded.get(c,{}).get(d,0.))
                         for c in counts.keys() | expanded.keys() for d in (1e-6,2e-6))/total
            self.assertLessEqual(error, bound+1e-13)
            self.assertLessEqual(bound, tolerance+1e-13)
            for d, expected in ((1e-6,26.),(2e-6,5.)):
                self.assertAlmostEqual(fsum(row.get(d,0.) for row in leaves.values()), expected)
            self.assertLessEqual(work, opts['max_contributions'])
            if tolerance == 2.:
                self.assertEqual(len(leaves),1)
                self.assertEqual(work,len(p))

    def test_direct_hierarchy_geometry_and_budget(self):
        from dustphysics.reconstruction import direct_hierarchy
        p = [parcel(2.)]
        opts = dict(bandwidth=lambda p: (.3,)*3, admit_support=lambda p,h: True,
                    max_parcels=1, max_contributions=10000, max_level=3,
                    relative_volume_l1=2.)
        leaves, bound, _ = direct_hierarchy(p, grid(), **opts,
                             admit_cell=lambda level,cell: level == 0)
        self.assertTrue(all(level == 0 for level,cell in leaves))
        self.assertEqual(bound,0.)
        with self.assertRaisesRegex(ValueError,'fluid geometry'):
            direct_hierarchy(p, grid(), **opts, admit_cell=lambda level,cell: False)
        with self.assertRaisesRegex(ValueError,'budget'):
            direct_hierarchy(p, grid(), **(opts | {'max_contributions':1}),
                             admit_cell=lambda level,cell: False)

    def test_dyadic_groups_reject_overlap_and_outside(self):
        from dustphysics.reconstruction import dyadic_groups
        self.assertEqual(dyadic_groups(grid(), {(2,(0,0,0)), (0,(7,7,7))}),
                         {2:{(0,0,0)}, 0:{(7,7,7)}})
        for invalid in ({(2,(0,0,0)), (0,(3,3,3))}, {(3,(1,0,0))},
                        {(4,(0,0,0))}, {(0,(-1,0,0))}):
            with self.assertRaises(ValueError):
                dyadic_groups(grid(), invalid)

    def test_direct_hierarchy_preserves_exact_temperature_populations(self):
        from dustphysics.reconstruction import direct_hierarchy
        p = [parcel(1.83, n=7.), parcel(2.1, n=19.), parcel(2.55, 2e-6, 5.)]
        for item, temperature in zip(p, (260., 340., 300.)):
            item.temperature_k = temperature
        opts = dict(bandwidth=lambda p: (.7,.5,.6), admit_support=lambda p,h: True,
                    admit_cell=lambda level,cell: True, max_level=3,
                    max_parcels=3, max_contributions=100000)
        for tolerance in (0., .2, 2.):
            cold, bound, work = direct_hierarchy(p,grid(),**opts,relative_volume_l1=tolerance)
            thermal, thermal_bound, thermal_work = direct_hierarchy(p,grid(),**opts,
                relative_volume_l1=tolerance,preserve_temperature=True)
            self.assertEqual(set(cold),set(thermal))
            self.assertEqual((bound,work),(thermal_bound,thermal_work))
            for key,row in thermal.items():
                for diameter,count in cold[key].items():
                    self.assertAlmostEqual(fsum(n for (d,t),n in row.items() if d==diameter),count)
            for item in p:
                key = item.diameter_m,item.temperature_k
                self.assertAlmostEqual(fsum(row.get(key,0.) for row in thermal.values()),item.multiplicity)
        for invalid in (None,0.,float('nan')):
            p[0].temperature_k = invalid
            with self.assertRaisesRegex(ValueError,'temperature'):
                direct_hierarchy(p,grid(),**opts,relative_volume_l1=.2,preserve_temperature=True)
