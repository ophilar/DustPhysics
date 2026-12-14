import unittest
from math import fsum
from dustphysics.coupling import Parcel, MaterialSample, UniformGrid, bulk_optics, spatial_optics

class SpatialTests(unittest.TestCase):
    def setUp(self):
        self.grid = UniformGrid((0,0,0),(1,2,3),(3,2,2))
        self.spectrum = (MaterialSample(550e-9,1.5,0.01), MaterialSample(4e-3,1.5,0))
        self.parcels = [Parcel((0,0,0),(0,0,0),1e-6,3),
                        Parcel((0.5,1,1),(0,0,0),2e-6,5),
                        Parcel((1,2,3),(0,0,0),1e-6,7)]

    def test_integrated_optics_conserved(self):
        cells = spatial_optics(self.parcels,self.grid,self.spectrum)
        self.assertEqual(set(cells),{(0,0,0),(1,1,1)})
        v = self.grid.cell_volume_m3
        whole = bulk_optics(self.parcels,12*v,self.spectrum)
        for j,w in enumerate(whole):
            for key in ("extinction_m_inv","absorption_m_inv","scattering_m_inv"):
                actual = fsum(getattr(rows[j],key)*v for rows in cells.values())
                target = getattr(w,key)*12*v
                self.assertAlmostEqual(actual/max(abs(target),1e-30),target/max(abs(target),1e-30),places=12)

    def test_domain_boundary(self):
        self.assertEqual(self.grid.cell((1,2,3)),(1,1,1))
        for x in ((3,0,0),(-0.1,0,0),(0,4,0),(0,0,6)):
            with self.assertRaises(ValueError):
                self.grid.cell(x)

    def test_empty_grid(self):
        self.assertEqual(spatial_optics([],self.grid,self.spectrum),{})
        for invalid in ((), (self.spectrum[0],) * 2):
            with self.assertRaisesRegex(ValueError, "distinct, explicit spectral samples"):
                spatial_optics([],self.grid,invalid)

    def test_reuse_identical_sphere_calculations_across_cells(self):
        from unittest.mock import patch
        from dustphysics.scattering import mie_sphere
        with patch("dustphysics.coupling.mie_sphere", wraps=mie_sphere) as solve:
            actual = spatial_optics(self.parcels,self.grid,self.spectrum)
            # Two distinct diameters, two wavelengths, three occupied diameter/cell pairs.
            self.assertEqual(solve.call_count,4)
        for cell, rows in actual.items():
            expected = bulk_optics([p for p in self.parcels if self.grid.cell(p.position_m)==cell],
                                   self.grid.cell_volume_m3,self.spectrum)
            self.assertEqual(rows,expected)

    def test_dense_volume_budget_checked_before_allocation(self):
        from dustphysics.transport import make_volume
        with self.assertRaisesRegex(ValueError, "budget"):
            make_volume(self.grid, 550e-9, {}, max_volume_bytes=1)

    def test_phase_rejects_excessive_volume_before_reading_parcels(self):
        from dustphysics.spatial_phase import spatial_phase_medium
        huge = UniformGrid((0,0,0),(1,1,1),(1024,1024,1024))
        def parcels():
            raise AssertionError("Parcels consumed before volume budget validation")
            yield
        with self.assertRaisesRegex(ValueError,"volume budget"):
            spatial_phase_medium(parcels(),huge,self.spectrum[0],initial_intervals=4,
                                 max_intervals=8,tolerance=.1,max_components=2,max_weight_bytes=1)

    def test_explicit_phase_resource_limits(self):
        from dustphysics.spatial_phase import spatial_phase_medium
        limits=dict(initial_intervals=4,max_intervals=8,tolerance=.1,max_components=10,max_weight_bytes=10000)
        with self.assertRaisesRegex(ValueError,"parcel budget"):
            spatial_phase_medium(self.parcels,self.grid,self.spectrum[0],**limits,max_parcels=1)
        with self.assertRaisesRegex(ValueError,"volume budget"):
            spatial_phase_medium(self.parcels,self.grid,self.spectrum[0],**limits,max_volume_bytes=1)
        with self.assertRaisesRegex(ValueError,"angular table budget"):
            spatial_phase_medium(self.parcels,self.grid,self.spectrum[0],**limits,max_table_values=1)

    def test_prebinned_optics_preserves_results_and_budget(self):
        from dustphysics.coupling import ParcelBins,cell_parcels
        bins=ParcelBins(self.parcels,self.grid)
        self.assertEqual(spatial_optics(bins,self.grid,self.spectrum),
                         spatial_optics(self.parcels,self.grid,self.spectrum))
        self.assertIs(cell_parcels(bins,self.grid),bins.cells)
        with self.assertRaisesRegex(ValueError,"parcel budget"):
            cell_parcels(bins,self.grid,max_parcels=1)
        with self.assertRaisesRegex(ValueError,"different grid"):
            cell_parcels(bins,UniformGrid((0,0,0),(1,1,1),(3,2,2)))

    def test_native_albedo_and_mixture_underflow(self):
        from dustphysics.transport import make_volume,native_fraction
        from dustphysics.coupling import BulkOptics
        wavelength=self.spectrum[0].wavelength_m
        with self.assertRaisesRegex(ValueError,"underflows"):
            make_volume(self.grid,wavelength,{(0,0,0):[BulkOptics(wavelength,1.,1.,1e-80)]})
        with self.assertRaisesRegex(ValueError,"complement"):
            native_fraction(1-1e-10,quantity="test")
        self.assertEqual(float(native_fraction(0.,quantity="test")),0.)
        self.assertEqual(float(native_fraction(1.,quantity="test")),1.)


    def test_prepared_counts_and_shared_mie_properties(self):
        from dustphysics.coupling import ParcelBins,cell_diameter_counts
        from dustphysics.scattering import MiePreparation,SphereCase,mie_cross_sections
        bins=ParcelBins(self.parcels,self.grid)
        self.assertIs(cell_diameter_counts(bins,self.grid),cell_diameter_counts(bins,self.grid))
        preparation=MiePreparation(max_entries=8)
        self.assertEqual(spatial_optics(bins,self.grid,self.spectrum,solve=preparation.sphere),
                         spatial_optics(bins,self.grid,self.spectrum))
        before=preparation.properties.cache_info()
        for sample in self.spectrum:
            case=SphereCase(5e-7,sample.wavelength_m,sample.n,sample.k)
            self.assertEqual(preparation.cross_sections(case),mie_cross_sections(case))
        after=preparation.properties.cache_info()
        self.assertEqual(after.misses,before.misses)
        self.assertEqual(after.hits-before.hits,2)


    def test_phase_and_bulk_share_population_coefficients(self):
        from dustphysics.scattering import population_cross_sections
        from dustphysics.spatial_phase import _prepare
        sample=self.spectrum[0]
        fields,_,_=_prepare(self.parcels,self.grid,sample,4,8,.1,10,10000,
                            exact=True,max_parcels=100,max_volume_bytes=10000,max_table_values=10000)
        expected=spatial_optics(self.parcels,self.grid,[sample])
        self.assertEqual({cell:tuple(rows) for cell,rows in fields.items()},expected)
        self.assertEqual(population_cross_sections({1:1e16,2:1,3:1},{1:(1.,1.,0.),2:(1.,1.,0.),3:(1.,1.,0.)}),
                         (1e16+2,1e16+2,0.))

    def test_cross_sections_prepared_once_per_exact_spectral_case(self):
        from unittest.mock import patch
        from dustphysics.scattering import sphere_cross_sections
        with patch("dustphysics.coupling.sphere_cross_sections",wraps=sphere_cross_sections) as cross:
            actual=spatial_optics(self.parcels,self.grid,self.spectrum)
            self.assertEqual(cross.call_count,4)
        for cell,rows in actual.items():
            expected=bulk_optics([p for p in self.parcels if self.grid.cell(p.position_m)==cell],
                                 self.grid.cell_volume_m3,self.spectrum)
            self.assertEqual(rows,expected)

    def test_weighted_parcel_support(self):
        from dustphysics.coupling import ParcelBins,parcel_sampling_summary
        p=[Parcel((.1,.1,.1),(0,0,0),1e-6,n) for n in (1.,1.,8.)]
        summary=parcel_sampling_summary(ParcelBins(p,self.grid).cells,self.grid)
        self.assertEqual(summary["mean_parcels_per_occupied_cell"],3.)
        self.assertAlmostEqual(summary["median_solid_volume_effective_parcels"],100/66)
        self.assertAlmostEqual(summary["solid_volume_weighted_effective_parcels"],100/66)
        empty=parcel_sampling_summary({},self.grid)
        self.assertIsNone(empty["median_solid_volume_effective_parcels"])
