import unittest
from math import fsum
from types import SimpleNamespace

from dustphysics.reconstruction import direct_hierarchy
from dustphysics.thermal import planck_wavelength, population_emissivity


class HierarchicalThermalPopulationTests(unittest.TestCase):
    def test_integrated_emission_preserves_size_and_temperature(self):
        grid=SimpleNamespace(shape=(8,)*3,origin_m=(0.,)*3,spacing_m=(.5,)*3)
        p=[SimpleNamespace(position_m=(x,2.,2.),diameter_m=d,temperature_k=t,multiplicity=n)
           for x,d,t,n in ((1.83,1e-6,260.,7.),(2.1,1e-6,340.,19.),(2.55,2e-6,300.,5.))]
        w=10e-6
        # Explicit analytical fixture areas, not computed or measured Mie values.
        absorption={1e-6:1e-12,2e-6:4e-12}
        expected=fsum(item.multiplicity*absorption[item.diameter_m]*
                      planck_wavelength(w,item.temperature_k) for item in p)
        for tolerance in (0.,.2,2.):
            leaves,_,_=direct_hierarchy(p,grid,bandwidth=lambda p:(.7,.5,.6),
                admit_support=lambda p,h:True,admit_cell=lambda level,cell:True,
                max_level=3,relative_volume_l1=tolerance,max_parcels=3,
                max_contributions=100000,preserve_temperature=True)
            actual=fsum(population_emissivity(row,.125*8**level,w,absorption)*.125*8**level
                        for (level,_),row in leaves.items())
            self.assertAlmostEqual(actual/expected,1.,places=13)
        mean=(7*260+19*340)/26
        wrong=26*absorption[1e-6]*planck_wavelength(w,mean)+5*absorption[2e-6]*planck_wavelength(w,300.)
        self.assertGreater(abs(wrong/expected-1),.001)

    def test_invalid_population(self):
        for weighted,volume,absorption in (({(1e-6,300.):1.},0.,{1e-6:1.}),
            ({(1e-6,300.):-1.},1.,{1e-6:1.}),({(1e-6,0.):1.},1.,{1e-6:1.}),
            ({(1e-6,300.):1.},1.,{1e-6:-1.}),({(1e-6,300.):1.},1.,{})):
            with self.assertRaises(ValueError):
                population_emissivity(weighted,volume,10e-6,absorption)

    def test_hierarchical_mie_thermal_matches_uniform_cell_reference(self):
        from dustphysics.coupling import MaterialSample, Parcel, UniformGrid
        from dustphysics.thermal import hierarchical_thermal_optics, parcel_thermal_optics
        grid=UniformGrid((0.,)*3,(.5,)*3,(4,)*3)
        # A level-one leaf has volume 1 m³. The reference uses exactly that
        # uniform representative cell with the same total populations.
        row={(1e-6,260.):7.,(1e-6,340.):19.,(2e-6,300.):5.}
        spectrum=(MaterialSample(8e-6,1.5,.02),MaterialSample(10e-6,1.6,.03))
        actual,emission=hierarchical_thermal_optics({(1,(0,0,0)):row},grid,spectrum)
        coarse=UniformGrid((0.,)*3,(1.,)*3,(2,)*3)
        p=[Parcel((.5,.5,.5),(0.,)*3,d,n,temperature_k=t) for (d,t),n in row.items()]
        expected,source=parcel_thermal_optics(p,coarse,spectrum)
        self.assertEqual(actual[(1,(0,0,0))],expected[(0,0,0)])
        self.assertEqual(emission[(1,(0,0,0))],source[(0,0,0)])
